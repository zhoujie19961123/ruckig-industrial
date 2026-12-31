#include <iomanip>
#include <iostream>
#include <vector>

#include <ruckig/ruckig.hpp>


using namespace ruckig;

int main() {
    const size_t dofs = 6;
    const double control_cycle = 0.001; // 1 kHz

    // DynamicDOFs keeps stack footprint small for high-DoF robots and supports -fno-exceptions -fno-rtti
    Ruckig<DynamicDOFs> otg(dofs, control_cycle);
    InputParameter<DynamicDOFs> input(dofs);
    OutputParameter<DynamicDOFs> output(dofs);

    input.current_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    input.current_velocity = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    input.target_position = {1.2, -0.8, 0.5, 0.4, -0.6, 0.3};
    input.target_velocity = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    input.max_velocity = {2.5, 2.5, 2.5, 3.0, 3.0, 3.5};
    input.max_acceleration = {8.0, 8.0, 8.0, 10.0, 10.0, 12.0};
    input.max_jerk = {60.0, 60.0, 60.0, 80.0, 80.0, 100.0};

    // Exception-free validation
    if (!otg.validate_input<false>(input)) {
        std::cerr << "Invalid input parameters." << std::endl;
        return 1;
    }

    Result res = otg.update(input, output);
    if (res != Result::Working && res != Result::Finished) {
        std::cerr << "Initial planning failed with code: " << static_cast<int>(res) << std::endl;
        return 1;
    }

    size_t ticks = 1;
    size_t replan_count = output.new_calculation ? 1 : 0;
    output.pass_to_input(input);

    while (res == Result::Working) {
        if (ticks == 150) {
            // Only modify one axis target -> triggers incremental dirty-axis Step 1/2 reuse on unchanged axes
            input.target_position[2] = 0.85;
            res = otg.update(input, output);
            if (output.new_calculation) {
                ++replan_count;
            }
        } else {
            // Target unchanged -> skip full input comparison with advance()
            res = otg.advance(output);
        }

        if (res != Result::Working && res != Result::Finished) {
            std::cerr << "Control loop failed with code: " << static_cast<int>(res) << std::endl;
            return 1;
        }

        output.pass_to_input(input);
        ++ticks;
    }

    const double duration = output.trajectory.get_duration();
    const double t_mid = 0.5 * duration;

    // Zero-allocation raw-pointer trajectory sampling
    std::vector<double> pos(dofs, 0.0);
    std::vector<double> vel(dofs, 0.0);
    std::vector<double> acc(dofs, 0.0);
    output.trajectory.at_time(t_mid, pos.data(), vel.data(), acc.data(), dofs);

    // Batch trajectory sampling with std::vector
    const std::vector<double> times = {0.0, t_mid, duration};
    std::vector<std::vector<double>> poss(times.size(), std::vector<double>(dofs, 0.0));
    std::vector<std::vector<double>> vels(times.size(), std::vector<double>(dofs, 0.0));
    std::vector<std::vector<double>> accs(times.size(), std::vector<double>(dofs, 0.0));
    output.trajectory.at_times(times, poss, vels, accs);

    std::cout << std::fixed << std::setprecision(4)
              << "Ticks: " << ticks
              << ", Replans: " << replan_count
              << ", Duration: " << duration << " [s]"
              << ", Mid pos[2]: " << pos[2]
              << ", Batch end pos[2]: " << poss.back()[2]
              << std::endl;
    return 0;
}
