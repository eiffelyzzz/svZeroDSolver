// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

#include "Solver.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

#include "csv_writer.h"

namespace {
// Internal ends proposed by aabrown100-git in #212. Keep the cap selection
// from #109 whenever available. A shared node contributes just one pair.
std::vector<std::pair<int, int>> vessel_ends(const Model& model) {
  std::set<std::pair<int, int>> ends;
  for (int i = 0; i < model.get_num_blocks(); ++i) {
    const auto* block = model.get_block(i);
    if (block->block_class != BlockClass::vessel) continue;
    for (const auto* nodes : {&block->inlet_nodes, &block->outlet_nodes}) {
      for (const auto* node : *nodes) {
        ends.emplace(node->flow_dof, node->pres_dof);
      }
    }
  }
  if (ends.empty()) {
    throw std::runtime_error(
        "Cycle-to-cycle error requires at least one "
        "vessel end with flow and pressure.");
  }
  return {ends.begin(), ends.end()};
}

// Keep the cap and Windkessel calculations unchanged. Use the same inclusive
// windows for internal ends, where a reversing signal may have zero net flow.
bool internal_means_converged(const std::vector<State>& states,
                              const std::vector<std::pair<int, int>>& ends,
                              const SimulationParameters& params) {
  const int n = params.sim_pts_per_cycle;
  const double roundoff = n * std::numeric_limits<double>::epsilon();
  bool converged = true;
  for (const auto& [flow, pressure] : ends) {
    for (int dof : {flow, pressure}) {
      double previous = 0.0, current = 0.0;
      double previous_peak = 0.0, current_peak = 0.0;
      for (int i = 0; i < n; ++i) {
        const double a = states[i].y[dof];
        const double b = states[n - 1 + i].y[dof];
        previous += a;
        current += b;
        previous_peak = std::max(previous_peak, std::abs(a));
        current_peak = std::max(current_peak, std::abs(b));
      }
      previous /= n;
      current /= n;
      if (!std::isfinite(previous) || !std::isfinite(current)) {
        throw std::runtime_error("Nonfinite vessel-end mean flow or pressure.");
      }
      // Allow cancellation only when both means are within the rounding
      // scale of their own n-term sum. Otherwise use relative change.
      if (std::abs(previous) <= roundoff * previous_peak &&
          std::abs(current) <= roundoff * current_peak)
        continue;
      if (std::abs(current - previous) >
          params.sim_cycle_to_cycle_error * std::abs(previous)) {
        converged = false;
      }
    }
  }
  return converged;
}
}  // namespace

Solver::Solver(const nlohmann::json& config) {
  validate_input(config);
  DEBUG_MSG("Read simulation parameters");
  simparams = load_simulation_params(config);
  DEBUG_MSG("Load model");
  this->model = std::shared_ptr<Model>(new Model());
  load_simulation_model(config, *this->model.get());

  resolve_cardiac_cycle_period(*this->model.get(), simparams);
  DEBUG_MSG("Load initial condition");
  initial_state = load_initial_condition(config, *this->model.get());

  DEBUG_MSG("Cardiac cycle period " << this->model->cardiac_cycle_period);

  if (!simparams.sim_coupled && simparams.use_cycle_to_cycle_error &&
      this->model->get_has_windkessel_bc()) {
    simparams.sim_num_cycles =
        int(ceil(-1 * this->model->get_largest_windkessel_time_constant() /
                 this->model->cardiac_cycle_period *
                 log(simparams.sim_cycle_to_cycle_error)));  // equation 21 of
                                                             // Pfaller 2021
    simparams.sim_num_time_steps =
        (simparams.sim_pts_per_cycle - 1) * simparams.sim_num_cycles + 1;
  }

  // Calculate time step size
  if (!simparams.sim_coupled) {
    simparams.sim_time_step_size = this->model->cardiac_cycle_period /
                                   (double(simparams.sim_pts_per_cycle) - 1.0);
  } else {
    simparams.sim_time_step_size = simparams.sim_external_step_size /
                                   (double(simparams.sim_num_time_steps) - 1.0);
  }

  sanity_checks();
}

void Solver::setup_initial() {
  state = initial_state;
  steady_history.clear();

  // Create steady initial condition
  if (simparams.sim_steady_initial) {
    DEBUG_MSG("Calculate steady initial condition");
    double time_step_size_steady = this->model->cardiac_cycle_period / 10.0;
    this->model->to_steady();

    Integrator integrator_steady(this->model.get(), time_step_size_steady,
                                 simparams.sim_rho_infty, simparams.sim_abs_tol,
                                 simparams.sim_nliter);

    for (int i = 0; i < 31; i++) {
      state = integrator_steady.step(state, time_step_size_steady * double(i));
    }

    // Keep the convergence history of the steady initialization, which is
    // discarded together with its integrator
    steady_history = integrator_steady.get_history();

    this->model->to_unsteady();
    this->model->clear_persistent_states();
  }

  // Use the initial condition (steady or user-provided) to set up parameters
  // which depend on the initial condition
  this->model->setup_initial_state_dependent_parameters(state);
  DEBUG_MSG("Setup initial");
}

void Solver::setup_integrator() {
  // Set-up integrator
  DEBUG_MSG("Setup time integration");
  integrator =
      Integrator(this->model.get(), simparams.sim_time_step_size,
                 simparams.sim_rho_infty, simparams.sim_abs_tol,
                 simparams.sim_nliter, simparams.sim_max_iter_error_to_warning);

  // Initialize loop
  states = std::vector<State>();
  times = std::vector<double>();

  if (simparams.output_all_cycles) {
    int num_states =
        simparams.sim_num_time_steps / simparams.output_interval + 1;
    states.reserve(num_states);
    times.reserve(num_states);

  } else {
    int num_states =
        simparams.sim_pts_per_cycle / simparams.output_interval + 1;
    states.reserve(num_states);
    times.reserve(num_states);
  }
  time = 0.0;
}

void Solver::run_integration() {
  // Run integrator
  DEBUG_MSG("Run time integration");
  int interval_counter = 0;
  int start_last_cycle =
      simparams.sim_num_time_steps - simparams.sim_pts_per_cycle;

  if (simparams.output_all_cycles || (0 >= start_last_cycle)) {
    times.push_back(time);
    states.push_back(std::move(state));
    DEBUG_MSG("Added initial state and time");
  }

  int num_time_pts_in_two_cycles;
  std::vector<State> states_last_two_cycles;
  int last_two_cycles_time_pt_counter = 0;

  if (simparams.use_cycle_to_cycle_error) {
    num_time_pts_in_two_cycles = 2 * (simparams.sim_pts_per_cycle - 1) + 1;
    states_last_two_cycles =
        std::vector<State>(num_time_pts_in_two_cycles, state);
    DEBUG_MSG("Initialized cycle to cycle error tracking with "
              << num_time_pts_in_two_cycles << " points");
  }

  for (int i = 1; i < simparams.sim_num_time_steps; i++) {
    if (simparams.use_cycle_to_cycle_error) {
      if (i == simparams.sim_num_time_steps - num_time_pts_in_two_cycles + 1) {
        states_last_two_cycles[last_two_cycles_time_pt_counter] = state;
        last_two_cycles_time_pt_counter += 1;
      }
    }

    state = integrator.step(state, time);

    if (simparams.use_cycle_to_cycle_error &&
        last_two_cycles_time_pt_counter > 0) {
      states_last_two_cycles[last_two_cycles_time_pt_counter] = state;
      last_two_cycles_time_pt_counter += 1;
    }

    interval_counter += 1;
    time = simparams.sim_time_step_size * double(i);

    if ((interval_counter == simparams.output_interval) ||
        (!simparams.output_all_cycles && (i == start_last_cycle))) {
      if (simparams.output_all_cycles || (i >= start_last_cycle)) {
        times.push_back(time);
        states.push_back(std::move(state));
      }
      interval_counter = 0;
    }
  }

  if (simparams.use_cycle_to_cycle_error) {
    auto vessel_caps_dof_indices = get_vessel_caps_dof_indices();

    if (!(this->model->get_has_windkessel_bc())) {
      const bool internal = vessel_caps_dof_indices.empty();
      if (internal) {
        vessel_caps_dof_indices = vessel_ends(*model);
        if (!std::isfinite(simparams.sim_cycle_to_cycle_error) ||
            simparams.sim_cycle_to_cycle_error <= 0.0) {
          throw std::runtime_error(
              "sim_cycle_to_cycle_percent_error must be finite and positive.");
        }
      }
      assert(last_two_cycles_time_pt_counter == num_time_pts_in_two_cycles);
      const auto converged = [&]() {
        if (internal) {
          return internal_means_converged(states_last_two_cycles,
                                          vessel_caps_dof_indices, simparams);
        }
        return check_vessel_cap_convergence(states_last_two_cycles,
                                            vessel_caps_dof_indices);
      };
      int extra_num_cycles = 0;
      while (!converged()) {
        if (internal && extra_num_cycles >= simparams.maximum_extra_cycles) {
          throw std::runtime_error(
              "Vessel-end means did not converge within maximum_extra_cycles=" +
              std::to_string(extra_num_cycles));
        }
        // The fallback must not extend a finite, nonrepeating input table.
        if (internal && extra_num_cycles == 0 &&
            model->has_nonperiodic_input()) {
          throw std::runtime_error(
              "Cannot automatically extend internal vessel-end checks with "
              "nonperiodic input. Use a fixed duration covered by the data.");
        }
        std::rotate(
            states_last_two_cycles.begin(),
            states_last_two_cycles.begin() + simparams.sim_pts_per_cycle - 1,
            states_last_two_cycles.end());

        last_two_cycles_time_pt_counter = simparams.sim_pts_per_cycle;
        for (size_t i = 1; i < simparams.sim_pts_per_cycle; i++) {
          state = integrator.step(state, time);

          states_last_two_cycles[last_two_cycles_time_pt_counter] = state;
          last_two_cycles_time_pt_counter += 1;
          interval_counter += 1;
          time = simparams.sim_time_step_size * double(i);

          if ((interval_counter == simparams.output_interval) ||
              (!simparams.output_all_cycles && (i == start_last_cycle))) {
            if (simparams.output_all_cycles || (i >= start_last_cycle)) {
              times.push_back(time);
              states.push_back(std::move(state));
            }
            interval_counter = 0;
          }
        }
        extra_num_cycles++;

        assert(last_two_cycles_time_pt_counter == num_time_pts_in_two_cycles);
      }
      std::cout << "Ran simulation for " << extra_num_cycles
                << " more cycles to converge flow and pressures at "
                << (internal ? "internal vessel ends" : "caps") << std::endl;
    } else {
      for (const std::pair<int, int>& dof_indices : vessel_caps_dof_indices) {
        std::pair<double, double> cycle_to_cycle_errors_in_flow_and_pressure =
            get_cycle_to_cycle_errors_in_flow_and_pressure(
                states_last_two_cycles, dof_indices);

        double cycle_to_cycle_error_flow =
            cycle_to_cycle_errors_in_flow_and_pressure.first;
        double cycle_to_cycle_error_pressure =
            cycle_to_cycle_errors_in_flow_and_pressure.second;
        std::cout << "Percent error between last two simulated cardiac cycles "
                     "for dof index "
                  << dof_indices.first
                  << " (mean flow)    : " << cycle_to_cycle_error_flow * 100.0
                  << std::endl;
        std::cout << "Percent error between last two simulated cardiac cycles "
                     "for dof index "
                  << dof_indices.second << " (mean pressure): "
                  << cycle_to_cycle_error_pressure * 100.0 << std::endl;
      }
    }
  }

  DEBUG_MSG("Avg. number of nonlinear iterations per time step: "
            << integrator.avg_nonlin_iter());

  // Make times start from 0
  if (!simparams.output_all_cycles) {
    double start_time = times[0];
    for (auto& time : times) {
      time -= start_time;
    }
  }
  DEBUG_MSG("Ran time integration");
}

void Solver::run() {
  setup_initial();
  setup_integrator();
  run_integration();
}

std::vector<std::pair<int, int>> Solver::get_vessel_caps_dof_indices() {
  std::vector<std::pair<int, int>> vessel_caps_dof_indices;

  for (size_t i = 0; i < this->model->get_num_blocks(); i++) {
    auto block = this->model->get_block(i);

    if (block->block_class == BlockClass::vessel) {
      if ((block->vessel_type == VesselType::inlet) ||
          (block->vessel_type == VesselType::both)) {
        int inflow_dof = block->inlet_nodes[0]->flow_dof;
        int inpres_dof = block->inlet_nodes[0]->pres_dof;
        std::pair<int, int> dofs{inflow_dof, inpres_dof};
        vessel_caps_dof_indices.push_back(dofs);
      } else if ((block->vessel_type == VesselType::outlet) ||
                 (block->vessel_type == VesselType::both)) {
        int outflow_dof = block->outlet_nodes[0]->flow_dof;
        int outpres_dof = block->outlet_nodes[0]->pres_dof;
        std::pair<int, int> dofs{outflow_dof, outpres_dof};
        vessel_caps_dof_indices.push_back(dofs);
      }
    }
  }

  return vessel_caps_dof_indices;
}

bool Solver::check_vessel_cap_convergence(
    const std::vector<State>& states_last_two_cycles,
    const std::vector<std::pair<int, int>>& vessel_caps_dof_indices) {
  double converged = true;
  for (const std::pair<int, int>& dof_indices : vessel_caps_dof_indices) {
    std::pair<double, double> cycle_to_cycle_errors_in_flow_and_pressure =
        get_cycle_to_cycle_errors_in_flow_and_pressure(states_last_two_cycles,
                                                       dof_indices);
    double cycle_to_cycle_error_flow =
        cycle_to_cycle_errors_in_flow_and_pressure.first;
    double cycle_to_cycle_error_pressure =
        cycle_to_cycle_errors_in_flow_and_pressure.second;

    if (cycle_to_cycle_error_flow > simparams.sim_cycle_to_cycle_error ||
        cycle_to_cycle_error_pressure > simparams.sim_cycle_to_cycle_error) {
      converged = false;
      break;
    }
  }

  return converged;
}

std::pair<double, double>
Solver::get_cycle_to_cycle_errors_in_flow_and_pressure(
    const std::vector<State>& states_last_two_cycles,
    const std::pair<int, int>& dof_indices) {
  double mean_flow_second_to_last_cycle = 0.0;
  double mean_pressure_second_to_last_cycle = 0.0;
  double mean_flow_last_cycle = 0.0;
  double mean_pressure_last_cycle = 0.0;

  for (size_t i = 0; i < simparams.sim_pts_per_cycle; i++) {
    mean_flow_second_to_last_cycle +=
        states_last_two_cycles[i].y[dof_indices.first];
    mean_pressure_second_to_last_cycle +=
        states_last_two_cycles[i].y[dof_indices.second];
    mean_flow_last_cycle +=
        states_last_two_cycles[simparams.sim_pts_per_cycle - 1 + i]
            .y[dof_indices.first];
    mean_pressure_last_cycle +=
        states_last_two_cycles[simparams.sim_pts_per_cycle - 1 + i]
            .y[dof_indices.second];
  }
  mean_flow_second_to_last_cycle /= simparams.sim_pts_per_cycle;
  mean_pressure_second_to_last_cycle /= simparams.sim_pts_per_cycle;
  mean_flow_last_cycle /= simparams.sim_pts_per_cycle;
  mean_pressure_last_cycle /= simparams.sim_pts_per_cycle;

  double cycle_to_cycle_error_flow =
      abs((mean_flow_last_cycle - mean_flow_second_to_last_cycle) /
          mean_flow_second_to_last_cycle);
  double cycle_to_cycle_error_pressure =
      abs((mean_pressure_last_cycle - mean_pressure_second_to_last_cycle) /
          mean_pressure_second_to_last_cycle);

  std::pair<double, double> cycle_to_cycle_errors_in_flow_and_pressure{
      cycle_to_cycle_error_flow, cycle_to_cycle_error_pressure};

  return cycle_to_cycle_errors_in_flow_and_pressure;
}

std::vector<double> Solver::get_times() const { return times; }

std::string Solver::get_full_result() const {
  std::string output;

  if (simparams.output_variable_based) {
    output = to_variable_csv(times, states, *this->model.get(),
                             simparams.output_mean_only,
                             simparams.output_derivative);

  } else {
    output =
        to_vessel_csv(times, states, *this->model.get(),
                      simparams.output_mean_only, simparams.output_derivative);
  }

  return output;
}

Eigen::VectorXd Solver::get_single_result(const std::string& dof_name) const {
  int dof_index = this->model->dofhandler.get_variable_index(dof_name);
  int num_states = states.size();
  Eigen::VectorXd result = Eigen::VectorXd::Zero(num_states);

  for (size_t i = 0; i < num_states; i++) {
    result[i] = states[i].y[dof_index];
  }

  return result;
}

double Solver::get_single_result_avg(const std::string& dof_name) const {
  int dof_index = this->model->dofhandler.get_variable_index(dof_name);
  int num_states = states.size();
  Eigen::VectorXd result = Eigen::VectorXd::Zero(num_states);

  for (size_t i = 0; i < num_states; i++) {
    result[i] = states[i].y[dof_index];
  }

  return result.mean();
}

void Solver::update_block_params(const std::string& block_name,
                                 const std::vector<double>& new_params) {
  auto block = this->model->get_block(block_name);

  if (new_params.size() != block->global_param_ids.size()) {
    throw std::runtime_error(
        "New parameter vector (given size = " +
        std::to_string(new_params.size()) +
        ") does not match number of parameters of block " + block_name +
        " (required size = " + std::to_string(block->global_param_ids.size()) +
        ")");
  }

  for (size_t i = 0; i < new_params.size(); i++) {
    this->model->get_parameter(block->global_param_ids[i])
        ->update(new_params[i]);
    // parameter_values vector needs to be seperately updated for constant
    // parameters. This does not need to be done for time-dependent parameters
    // because it is handled in Model::update_time
    this->model->update_parameter_value(block->global_param_ids[i],
                                        new_params[i]);
  }
}

std::vector<double> Solver::read_block_params(const std::string& block_name) {
  auto block = this->model->get_block(block_name);
  std::vector<double> params(block->global_param_ids.size());
  for (size_t i = 0; i < block->global_param_ids.size(); i++) {
    params[i] = this->model->get_parameter_value(block->global_param_ids[i]);
  }
  return params;
}

void Solver::sanity_checks() {
  // Check that steady initial is not used with ClosedLoopHeartAndPulmonary
  if ((simparams.sim_steady_initial == true) &&
      (this->model->has_block("CLH"))) {
    std::runtime_error(
        "ERROR: Steady initial condition is not compatible with "
        "ClosedLoopHeartAndPulmonary block.");
  }
}

void Solver::write_result_to_csv(const std::string& filename) const {
  DEBUG_MSG("Write output");
  std::ofstream ofs(filename);
  ofs << get_full_result();
  ofs.close();
}

ConvergenceHistory Solver::get_convergence_history() const {
  ConvergenceHistory history = steady_history;
  history.append(integrator.get_history());
  return history;
}

std::vector<int> Solver::get_nonlinear_iterations() const {
  return get_convergence_history().iterations;
}

std::vector<double> Solver::get_step_residuals() const {
  return get_convergence_history().residual;
}

std::vector<std::string> Solver::get_step_residual_equations() const {
  const std::vector<int> dofs = get_convergence_history().residual_dof;
  const auto& equations = this->model->dofhandler.equations;
  std::vector<std::string> names;
  names.reserve(dofs.size());

  for (int dof : dofs) {
    if (dof >= 0 && dof < static_cast<int>(equations.size())) {
      names.push_back(equations[dof]);
    } else {
      names.push_back("unknown");
    }
  }

  return names;
}

std::vector<double> Solver::get_step_times() const {
  return get_convergence_history().time;
}

std::vector<std::string> Solver::get_step_phases() const {
  std::vector<std::string> phases(steady_history.size(), "steady_initial");
  phases.resize(steady_history.size() + integrator.get_history().size(),
                "transient");
  return phases;
}

std::string Solver::get_convergence_history_csv() const {
  const ConvergenceHistory history = get_convergence_history();
  const std::vector<std::string> phases = get_step_phases();
  const std::vector<std::string> equations = get_step_residual_equations();

  std::ostringstream out;
  out << "time,phase,iterations,residual,equation\n";
  out << std::scientific << std::setprecision(16);

  for (size_t i = 0; i < history.size(); i++) {
    out << history.time[i] << "," << phases[i] << "," << history.iterations[i]
        << "," << history.residual[i] << "," << equations[i] << "\n";
  }

  return out.str();
}

void Solver::write_convergence_history_to_csv(
    const std::string& filename) const {
  std::ofstream ofs(filename);
  ofs << get_convergence_history_csv();
  ofs.close();
}

bool Solver::output_convergence_history() const {
  return simparams.output_convergence_history;
}

std::string convergence_history_filename(const std::string& result_filename) {
  const std::string extension = ".csv";
  std::string stem = result_filename;

  if (stem.size() >= extension.size() &&
      stem.compare(stem.size() - extension.size(), extension.size(),
                   extension) == 0) {
    stem.erase(stem.size() - extension.size());
  }

  return stem + "_convergence" + extension;
}
