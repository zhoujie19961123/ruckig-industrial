#define DOCTEST_CONFIG_IMPLEMENT
#include <doctest/doctest.h>

#include <cfenv>
#include <cmath>
#include <cstring>
#include <deque>
#include <limits>
#include <random>
#include <optional>
#include "randomizer.hpp"

#include <ruckig/error.hpp>
#include <ruckig/ruckig.hpp>


using namespace ruckig;


//! Fixed-size custom vector intentionally omitting .size()/.resize() to guard C++17/20 SFINAE compatibility (SF-1)
template<class T, size_t DOFs>
class NoSizeFixedVec {
    std::array<T, DOFs> data {};

public:
    NoSizeFixedVec() = default;
    NoSizeFixedVec(std::initializer_list<T> a) {
        size_t i {0};
        for (const auto& v : a) {
            if (i < DOFs) {
                data[i++] = v;
            }
        }
    }

    const T& operator[](size_t i) const { return data[i]; }
    T& operator[](size_t i) { return data[i]; }
    bool operator==(const NoSizeFixedVec& rhs) const { return data == rhs.data; }
    bool operator!=(const NoSizeFixedVec& rhs) const { return data != rhs.data; }
};


int seed {42};
size_t number_trajectories {256 * 1024}; // Some user variable you want to be able to set
size_t position_random_3, random_3_high, random_discrete_3, random_direction_3, position_second_random_3;
size_t velocity_random_3, velocity_random_discrete_3, velocity_second_random_3;

std::normal_distribution<double> position_dist {0.0, 4.0};
std::normal_distribution<double> dynamic_dist {0.0, 0.8};
std::uniform_real_distribution<double> limit_dist {0.08, 16.0};
std::uniform_real_distribution<double> limit_dist_high {10.0, 1000000.0};
std::uniform_real_distribution<double> min_limit_dist {-16.0, -0.08};


template<class T, size_t DOFs>
class MinimalRuntimeVector {
    std::deque<T> data;

public:
    MinimalRuntimeVector() {}
    MinimalRuntimeVector(std::initializer_list<T> a) {
        data.resize(a.size());
        std::copy_n(a.begin(), a.size(), std::begin(data));
    }

    T operator[](size_t i) const {
        return data[i];
    }

    T& operator[](size_t i) {
        return data[i];
    }

    size_t size() const {
        return data.size();
    }

    void resize(size_t size) {
        data.resize(size);
    }

    bool operator==(const MinimalRuntimeVector<T, DOFs>& rhs) const {
        for (size_t dof = 0; dof < data.size(); ++dof) {
            if (data[dof] != rhs[dof]) {
                return false;
            }
        }
        return true;
    }
};


template<size_t DOFs, class OTGType>
void check_duration(OTGType& ruckig, InputParameter<DOFs>& input, double duration) {
    OutputParameter<DOFs> output;

    while (ruckig.update(input, output) == Result::Working) {
        input.current_position = output.new_position;
        input.current_velocity = output.new_velocity;
        input.current_acceleration = output.new_acceleration;
    }

    CHECK( output.trajectory.get_duration() == doctest::Approx(duration) );
}


template<size_t DOFs, class OTGType>
void check_calculation(OTGType& ruckig, InputParameter<DOFs>& input) {
    OutputParameter<DOFs> output;

    CAPTURE( input );

    auto result = ruckig.update(input, output);
    if (result == Result::ErrorTrajectoryDuration) {
        return;
    }

    CHECK( (result == Result::Working || (result == Result::Finished && output.trajectory.get_duration() < 0.005)) );
    CHECK( output.trajectory.get_duration() >= 0.0 );

    for (size_t dof = 0; dof < ruckig.degrees_of_freedom; ++dof) {
        CHECK_FALSE( (std::isnan(output.new_position[dof]) || std::isnan(output.new_velocity[dof]) || std::isnan(output.new_acceleration[dof])) );
    }
}


template<size_t DOFs, class OTGType>
size_t step_through_and_check_calculation(OTGType& ruckig, InputParameter<DOFs>& input, size_t max_number_checks) {
    OutputParameter<DOFs> output;
    OTGType ruckig_second {0.001};

    check_calculation<DOFs, OTGType>(ruckig, input);

    size_t number_checks {1};
    while (ruckig.update(input, output) == Result::Working) {
        input.current_position = output.new_position;
        input.current_velocity = output.new_velocity;
        input.current_acceleration = output.new_acceleration;

        // Or randomize input with small noise here?
        check_calculation<DOFs, OTGType>(ruckig_second, input);

        number_checks += 1;
        if (number_checks == max_number_checks) {
            break;
        }
    }

    return number_checks;
}


template<size_t DOFs, class OTGType, class OTGCompType>
void check_comparison(OTGType& ruckig, InputParameter<DOFs>& input, OTGCompType& ruckig_comparison) {
    OutputParameter<DOFs> output;

    CAPTURE( input );

    auto result = ruckig.update(input, output);
    if (result == Result::ErrorTrajectoryDuration) {
        return;
    }

    CHECK( (result == Result::Working || (result == Result::Finished && output.trajectory.get_duration() < 0.005)) );

    OutputParameter<DOFs> output_comparison;
    auto result_comparison = ruckig_comparison.update(input, output_comparison);
    CHECK( output.trajectory.get_duration() <= doctest::Approx(output_comparison.trajectory.get_duration()) );
}


template<class T>
bool array_eq(const T& first, const T& second) {
    for (size_t dof = 0; dof < first.size(); ++dof) {
        if (first[dof] != doctest::Approx(second[dof])) {
            return false;
        }
    }
    return true;
}


TEST_CASE("trajectory") {
    RuckigThrow<DynamicDOFs> ruckig {3, 0.005};
    InputParameter input {3};
    OutputParameter output {3};

    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {1.0, -3.0, 2.0};
    input.target_velocity = {0.0, 0.3, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};

    Trajectory traj {3};
    auto result = ruckig.calculate(input, traj);

    CHECK( result == Result::Working );
    CHECK( traj.get_duration() == doctest::Approx(4.0) );

    result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(4.0) );

    SUBCASE("at-time") {
        std::vector<double> new_position(3), new_velocity(3), new_acceleration(3), new_jerk(3);
        output.trajectory.at_time(0.0, new_position, new_velocity, new_acceleration);
        CHECK( array_eq(new_position, input.current_position) );
        CHECK( array_eq(new_velocity, input.current_velocity) );
        CHECK( array_eq(new_acceleration, input.current_acceleration) );

        output.trajectory.at_time(output.trajectory.get_duration(), new_position, new_velocity, new_acceleration);
        CHECK( array_eq(new_position, input.target_position) );
        CHECK( array_eq(new_velocity, input.target_velocity) );
        CHECK( array_eq(new_acceleration, input.target_acceleration) );

        size_t new_section;
        output.trajectory.at_time(2.0, new_position, new_velocity, new_acceleration, new_jerk, new_section);
        CHECK( array_eq(new_position, {0.5, -2.6871268303, 1.0}) );
        CHECK( array_eq(new_jerk, {0.0, 0.0, -1.0}) );
        CHECK( new_section == 0 );

        output.trajectory.at_time(5.0, new_position, new_velocity, new_acceleration, new_jerk, new_section);
        CHECK( array_eq(new_jerk, {0.0, 0.0, 0.0}) );
        CHECK( new_section == 1 );
    }

    SUBCASE("at-time-single-dof") {
        RuckigThrow<1> ruckig {0.005};
        InputParameter<1> input;
        OutputParameter<1> output;

        input.current_position = {0.0};
        input.target_position = {1.0};
        input.max_velocity = {1.0};
        input.max_acceleration = {1.0};
        input.max_jerk = {1.0};

        Trajectory<1> traj;
        auto result = ruckig.calculate(input, traj);

        CHECK( result == Result::Working );
        CHECK( traj.get_duration() == doctest::Approx(3.1748) );

        std::array<double, 1> new_position, new_velocity, new_acceleration;
        traj.at_time(0.0, new_position, new_velocity, new_acceleration);
        CHECK( array_eq(new_position, input.current_position) );

        double new_position_element, new_velocity_element, new_acceleration_element;
        traj.at_time(0.0, new_position_element, new_velocity_element, new_acceleration_element);
        CHECK( new_position_element == doctest::Approx(input.current_position[0]) );

        traj.at_time(3.1748 / 2, new_position_element, new_velocity_element, new_acceleration_element);
        CHECK( new_position_element == doctest::Approx(0.5) );
    }

    SUBCASE("independent-min-durations") {
        const auto independent_min_durations = output.trajectory.get_independent_min_durations();
        CHECK( independent_min_durations[0] == doctest::Approx(3.1748021039) );
        CHECK( independent_min_durations[1] == doctest::Approx(3.6860977315) );
        CHECK( independent_min_durations[2] == doctest::Approx(output.trajectory.get_duration()) );
    }

    SUBCASE("first-time-at-position") {
        CHECK( output.trajectory.get_first_time_at_position(0, 0.0).value() == doctest::Approx(0.0) );
        CHECK( output.trajectory.get_first_time_at_position(0, 0.5).value() == doctest::Approx(2.0) );
        CHECK( output.trajectory.get_first_time_at_position(0, 1.0).value() == doctest::Approx(4.0) );
        CHECK( output.trajectory.get_first_time_at_position(1, -3.0).value() == doctest::Approx(2.6004877902) );
        CHECK( output.trajectory.get_first_time_at_position(1, -3.1).value() == doctest::Approx(2.8644154489) );
        CHECK( output.trajectory.get_first_time_at_position(2, 0.05).value() == doctest::Approx(0.6694329501) );

        CHECK_FALSE( output.trajectory.get_first_time_at_position(0, -1.0) );
        CHECK_FALSE( output.trajectory.get_first_time_at_position(1, -3.4) );
        CHECK_FALSE( output.trajectory.get_first_time_at_position(6, 0.0) );
    }

    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {1.0, -3.0, 2.0};
    input.target_velocity = {2.0, 0.3, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};

    CHECK_THROWS_WITH_AS( ruckig.update(input, output), doctest::Contains("exceeds its maximum velocity limit"), RuckigError);
    CHECK_FALSE( output.new_calculation );

    input.target_velocity = {0.2, -0.3, 0.8};
    result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.new_calculation );

    input.minimum_duration = 12.0;
    result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(12.0) );


    input.current_position = {1300.0, 0.0, 0.02};
    input.current_velocity = {1200.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {1400.0, 0.0, 0.02};
    input.target_velocity = {0.0, 0.0, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0};
    input.max_velocity = {800.0, 1.0, 1.0};
    input.max_acceleration = {40000.0, 1.0, 1.0};
    input.max_jerk = {200000.0, 1.0, 1.0};
    input.minimum_duration = std::nullopt;
    result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(0.167347) );

    const auto independent_min_durations = output.trajectory.get_independent_min_durations();
    CHECK( independent_min_durations[0] == doctest::Approx(output.trajectory.get_duration()) );
    CHECK( independent_min_durations[1] == doctest::Approx(0.0) );
    CHECK( independent_min_durations[2] == doctest::Approx(0.0) );
}

TEST_CASE("input-validation") {
    RuckigThrow<DynamicDOFs> ruckig {2};
    InputParameter input {2};

    const double nan = std::nan("");

    input.current_position = {0.0, -2.0};
    input.current_velocity = {0.0, 0.0};
    input.current_acceleration = {0.0, 0.0};
    input.target_position = {1.0, -3.0};
    input.target_velocity = {0.0, 0.3};
    input.target_acceleration = {0.0, 0.0};
    input.max_velocity = {1.0, 1.0};
    input.max_acceleration = {1.0, 1.0};
    input.max_jerk = {1.0, 1.0};

    CHECK( ruckig.validate_input(input) );
    CHECK( ruckig.validate_input<false>(input) );

    input.max_jerk = {1.0, nan};
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input), doctest::Contains("maximum jerk limit"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input) );

    input.max_jerk = {1.0, 1.0};
    input.current_position = {1.0, nan};
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input), doctest::Contains("current position"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input) );

    input.current_position = {1.0, 1.0};
    input.max_acceleration = {1.0, -1.0};
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input), doctest::Contains("maximum acceleration limit"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input) );

    input.max_acceleration = {1.0, 1.0};
    input.max_velocity = {1.0, -1.0};
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input), doctest::Contains("maximum velocity limit"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input) );

    input.max_velocity = {1.0, 1.0};
    input.target_velocity = {0.0, 1.3};
    CHECK( ruckig.validate_input(input, false, false) );
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input), doctest::Contains("exceeds its maximum velocity limit"), RuckigError);
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input, false, true), doctest::Contains("exceeds its maximum velocity limit"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input, false, true) );
    CHECK_FALSE( ruckig.validate_input<false>(input) );

    input.target_velocity = {0.0, 0.3};
    input.current_velocity = {2.0, 0.0};
    CHECK( ruckig.validate_input(input, false, false) );
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input, true, false), doctest::Contains("exceeds its maximum velocity limit"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input, true, false) );
    CHECK_FALSE( ruckig.validate_input<false>(input, true, true) );
    CHECK( ruckig.validate_input(input) );

    input.current_velocity = {1.0, 0.0};
    input.current_acceleration = {-1.0, 0.0};
    CHECK( ruckig.validate_input(input) );
    CHECK( ruckig.validate_input(input, true, true) );

    input.current_velocity = {1.0, 0.0};
    input.current_acceleration = {1.0, 0.0};
    CHECK( ruckig.validate_input(input) );
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input, true, true), doctest::Contains("will exceed its maximum velocity limit"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input, true, true) );

    input.current_velocity = {0.72, 0.0};
    input.current_acceleration = {0.72, 0.0};
    CHECK( ruckig.validate_input(input, true, true) );

    input.current_velocity = {0.0, 0.0};
    input.current_acceleration = {0.0, 0.0};
    input.target_velocity = {0.0, 0.72};
    input.target_acceleration = {0.0, 0.72};
    CHECK( ruckig.validate_input(input) );
    CHECK( ruckig.validate_input<false>(input) );

    input.target_velocity = {0.0, 1.0};
    input.target_acceleration = {0.0, 1.0};
    CHECK( ruckig.validate_input(input) );

    input.target_velocity = {0.0, 1.0};
    input.target_acceleration = {0.0, -0.0001};
    CHECK_THROWS_WITH_AS( ruckig.validate_input(input), doctest::Contains("will exceed its maximum velocity"), RuckigError);
    CHECK_FALSE( ruckig.validate_input<false>(input) );
}

TEST_CASE("enabled") {
    RuckigThrow<DynamicDOFs> ruckig {3, 0.005};
    InputParameter input {3};
    OutputParameter output {3};

    input.enabled = {true, false, false};
    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {0.0, 0.1, 0.0};
    input.current_acceleration = {0.0, 0.0, -0.2};
    input.target_position = {1.0, -3.0, 2.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};

    Result result = ruckig.update(input, output);
    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(3.1748021039) );

    std::vector<double> new_position(3), new_velocity(3), new_acceleration(3);
    output.trajectory.at_time(0.0, new_position, new_velocity, new_acceleration);
    array_eq(new_position, input.current_position);
    array_eq(new_velocity, input.current_velocity);
    array_eq(new_acceleration, input.current_acceleration);

    output.trajectory.at_time(output.trajectory.get_duration(), new_position, new_velocity, new_acceleration);
    array_eq(new_position, {input.target_position[0], -1.6825197896, -1.0079368399});

    // Make sure that disabled DoFs overwrite prior blocks
    input.enabled = {true, true, true};
    input.current_position = {0.0, 0.0, 0.0};
    input.target_position = {100.0, -3000.0, 2000.0};
    input.target_velocity = {1.0, 1.0, 1.0};
    result = ruckig.update(input, output);

    input.enabled = {false, false, true};
    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {0.0, 0.2, 0.0};
    input.current_acceleration = {0.0, 0.2, 0.0};
    input.target_position = {1.0, -3.0, 2.0};
    input.target_velocity = {0.0, 0.0, 0.2};
    input.target_acceleration = {0.0, 0.0, -0.1};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};

    result = ruckig.update(input, output);
    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(3.6578610221) );
}

TEST_CASE("phase-synchronization") {
    RuckigThrow<3> ruckig {0.005};
    InputParameter<3> input;
    OutputParameter<3> output;
    Trajectory<3> traj;
    std::array<double, 3> new_position, new_velocity, new_acceleration;

    input.current_position = {0.0, -2.0, 0.0};
    input.target_position = {1.0, -3.0, 2.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};
    input.synchronization = Synchronization::Phase;
    auto result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK( traj.get_duration() == doctest::Approx(4.0) );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    result = ruckig.update(input, output);
    output.trajectory.at_time(1.0, new_position, new_velocity, new_acceleration);
    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(4.0) );
    CHECK( array_eq(new_position, {0.0833333333, -2.0833333333, 0.1666666667}) );
    CHECK( array_eq(output.trajectory.get_profiles()[0][0].t, output.trajectory.get_profiles()[0][1].t) );
    CHECK( array_eq(output.trajectory.get_profiles()[0][0].t, output.trajectory.get_profiles()[0][2].t) );

    input.current_position = {0.0, -2.0, 0.0};
    input.target_position = {10.0, -3.0, 2.0};
    input.max_velocity = {10.0, 2.0, 1.0};
    input.max_acceleration = {10.0, 2.0, 1.0};
    input.max_jerk = {10.0, 2.0, 1.0};
    result = ruckig.update(input, output);
    output.trajectory.at_time(1.0, new_position, new_velocity, new_acceleration);
    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(4.0) );
    CHECK( array_eq(new_position, {0.8333333333, -2.0833333333, 0.1666666667}) );
    CHECK( array_eq(output.trajectory.get_profiles()[0][0].t, output.trajectory.get_profiles()[0][1].t) );
    CHECK( array_eq(output.trajectory.get_profiles()[0][0].t, output.trajectory.get_profiles()[0][2].t) );

    // Test equal start and target state
    input.current_position = {1.0, -2.0, 3.0};
    input.target_position = {1.0, -2.0, 3.0};
    result = ruckig.update(input, output);
    output.trajectory.at_time(0.0, new_position, new_velocity, new_acceleration);
    CHECK( result == Result::Finished );
    CHECK( output.trajectory.get_duration() == doctest::Approx(0.0) );
    CHECK( array_eq(new_position, {1.0, -2.0, 3.0}) );
    CHECK( array_eq(output.trajectory.get_profiles()[0][0].t, output.trajectory.get_profiles()[0][1].t) );
    CHECK( array_eq(output.trajectory.get_profiles()[0][0].t, output.trajectory.get_profiles()[0][2].t) );

    input.current_position = {0.0, 0.0, 0.0};
    input.current_velocity = {0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {0.0, 0.0, 0.0};
    input.target_velocity = {0.2, 0.3, 0.4};
    input.target_acceleration = {0.0, 0.0, 0.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.current_position = {0.0, 0.0, 0.0};
    input.current_velocity = {0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {0.0, 0.0, 0.01};
    input.target_velocity = {0.2, 0.3, 0.4};
    input.target_acceleration = {0.0, 0.0, 0.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK_FALSE( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK_FALSE( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.current_position = {0.0, 0.0, 0.0};
    input.current_velocity = {0.4, 0.15, 0.2};
    input.current_acceleration = {0.8, 0.3, 0.4};
    input.target_position = {0.0, 0.0, 0.0};
    input.target_velocity = {0.0, 0.0, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.max_velocity = {1.0, 0.2, 1.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK_FALSE( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK_FALSE( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.current_position = {0.0, 0.02, 1.0};
    input.current_velocity = {-0.2, 0.15, 0.2};
    input.current_acceleration = {-0.4, 0.3, 0.4};
    input.target_position = {0.03, 0.0, 0.0};
    input.target_velocity = {-0.02, 0.015, 0.02};
    input.target_acceleration = {0.0, 0.0, 0.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {1.0, 1.0, 1.0};
    input.control_interface = ControlInterface::Velocity;
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.max_jerk = {1.0, 0.1, 1.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.target_acceleration = {0.01, 0.0, 0.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
    CHECK_FALSE( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
    CHECK_FALSE( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][2].t) );

    input.current_position = {0.0, 0.0, 0.0};
    input.current_velocity = {0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {0.0, 0.0, 0.0};
    input.target_velocity = {0.0, 0.0, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0};
    result = ruckig.calculate(input, traj);
    CHECK( result == Result::Working );
}

TEST_CASE("zero-limits") {
    RuckigThrow<DynamicDOFs> ruckig {3, 0.005};
    InputParameter input {3};
    OutputParameter output {3};

    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {0.2, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0};
    input.target_position = {1.0, -3.0, 0.0};
    input.target_velocity = {0.2, 0.0, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {0.0, 1.0, 0.0};
    input.max_jerk = {0.0, 1.0, 0.0};

    auto result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(5.0) );


    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {-0.2, 0.0, 0.0};
    input.current_acceleration = {1.0, 0.0, 0.0};
    input.target_position = {0.4, -3.0, 0.0};
    input.target_velocity = {0.8, 0.0, 0.0};
    input.target_acceleration = {1.0, 0.0, 0.0};
    input.max_velocity = {1.0, 200.0, 1.0};
    input.max_acceleration = {1.0, 200.0, 0.0};
    input.max_jerk = {0.0, 200.0, 0.0};

    CHECK_THROWS_WITH_AS( ruckig.update(input, output), doctest::Contains("zero limits conflict in step 1"), RuckigError);


    input.target_position = {0.3, -3.0, 0.0};
    input.max_velocity = {1.0, 2.0, 1.0};
    input.max_acceleration = {1.0, 2.0, 0.0};
    input.max_jerk = {0.0, 2.0, 0.0};

    CHECK_THROWS_WITH_AS( ruckig.update(input, output), doctest::Contains("zero limits conflict with other"), RuckigError);


    input.control_interface = ControlInterface::Velocity;
    input.current_position = {0.0, -2.0, 0.0};
    input.current_velocity = {-0.2, 0.0, 0.0};
    input.current_acceleration = {1.0, 0.0, 0.2};
    input.target_position = {0.4, -3.0, 0.0};
    input.target_velocity = {0.9, 0.5, 0.4};
    input.target_acceleration = {1.0, 0.0, 0.2};
    input.max_velocity = {1.0, 2.0, 1.0};
    input.max_acceleration = {1.0, 2.0, 6.0};
    input.max_jerk = {0.0, 2.0, 0.0};

    CHECK_THROWS_WITH_AS( ruckig.update(input, output), doctest::Contains("zero limits conflict with other"), RuckigError);

    input.max_jerk = {1.0, 2.0, 0.0};

    result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(2.0) );

    input.max_jerk = {0.0, 2.0, 20.0};

    result = ruckig.update(input, output);

    CHECK( result == Result::Working );
    CHECK( output.trajectory.get_duration() == doctest::Approx(1.1) );
}

TEST_CASE("custom-vector-type") {
    SUBCASE("DOFs run-time") {
        RuckigThrow<DynamicDOFs, MinimalRuntimeVector> ruckig {3, 0.005};
        InputParameter<DynamicDOFs, MinimalRuntimeVector> input {3};
        OutputParameter<DynamicDOFs, MinimalRuntimeVector> output {3};

        input.current_position = {0.0, -2.0, 0.0};
        input.current_velocity = {0.0, 0.0, 0.0};
        input.current_acceleration = {0.0, 0.0, 0.0};
        input.target_position = {1.0, -3.0, 2.0};
        input.target_velocity = {0.0, 0.3, 0.0};
        input.target_acceleration = {0.0, 0.0, 0.0};
        input.max_velocity = {1.0, 1.0, 1.0};
        input.max_acceleration = {1.0, 1.0, 1.0};
        input.max_jerk = {1.0, 1.0, 1.0};

        auto result = ruckig.update(input, output);

        CHECK( result == Result::Working );
        CHECK( output.trajectory.get_duration() == doctest::Approx(4.0) );

        MinimalRuntimeVector<double, DynamicDOFs> new_position, new_velocity, new_acceleration;
        new_position.resize(3);
        new_velocity.resize(3);
        new_acceleration.resize(3);
        output.trajectory.at_time(0.0, new_position, new_velocity, new_acceleration);
        CHECK( new_position[0] == doctest::Approx(input.current_position[0]) );
        CHECK( new_position[1] == doctest::Approx(input.current_position[1]) );
        CHECK( new_position[2] == doctest::Approx(input.current_position[2]) );
    }

    SUBCASE("DOFs compile-time without size() (SF-1)") {
        Ruckig<3, NoSizeFixedVec> rk {0.005};
        InputParameter<3, NoSizeFixedVec> input;
        OutputParameter<3, NoSizeFixedVec> output;

        input.current_position = {0.0, -2.0, 0.0};
        input.current_velocity = {0.0, 0.0, 0.0};
        input.current_acceleration = {0.0, 0.0, 0.0};
        input.target_position = {1.0, -3.0, 2.0};
        input.target_velocity = {0.0, 0.3, 0.0};
        input.target_acceleration = {0.0, 0.0, 0.0};
        input.max_velocity = {1.0, 1.0, 1.0};
        input.max_acceleration = {1.0, 1.0, 1.0};
        input.max_jerk = {1.0, 1.0, 1.0};

        CHECK( rk.validate_input<false>(input) );
        CHECK( rk.update(input, output) == Result::Working );
        CHECK( output.trajectory.get_duration() == doctest::Approx(4.0) );
        CHECK( output.new_calculation );

        // Second tick reuses trajectory via operator!= without calling .size()
        output.pass_to_input(input);
        CHECK( rk.update(input, output) == Result::Working );
        CHECK_FALSE( output.new_calculation );

        NoSizeFixedVec<double, 3> p, v, a;
        output.trajectory.at_time(output.trajectory.get_duration(), p, v, a);
        CHECK( p[0] == doctest::Approx(1.0) );
        CHECK( p[1] == doctest::Approx(-3.0) );
        CHECK( p[2] == doctest::Approx(2.0) );

        NoSizeFixedVec<Bound, 3> ext;
        output.trajectory.get_position_extrema(ext);
        CHECK( ext[2].max == doctest::Approx(2.0) );

        input.intermediate_positions = {{0.5, -2.5, 1.0}, {0.5, 0.0, 1.0}};
        const auto filtered = rk.filter_intermediate_positions(input, {0.01, 0.01, 0.01});
        CHECK( filtered.size() == 2 );
    }
}

TEST_CASE("multi-dof-synchronization") {
    SUBCASE("brake-and-extremal-duration-boundary") {
        RuckigThrow<7> ruckig {0.001};
        InputParameter<7> input;
        Trajectory<7> traj;

        // Identical braking joints that previously triggered -111 due to t_profile vs t_min mismatch
        input.current_position = {-2.07377802499834, -2.07377802499834, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.current_velocity = {2.355517856123332, 2.355517856123332, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.current_acceleration = {19.52444907407757, 19.52444907407757, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.target_position = {-0.4447610881447533, -0.4447610881447533, 0.1, 0.1, 0.1, 0.1, 0.1};
        input.target_velocity = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.target_acceleration = {0.4445442898662528, 0.4445442898662528, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.max_velocity = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        input.max_acceleration = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
        input.max_jerk = {100.0, 100.0, 100.0, 100.0, 100.0, 100.0, 100.0};

        auto result = ruckig.calculate(input, traj);
        CHECK( result == Result::Working );

        std::array<double, 7> p, v, a;
        traj.at_time(traj.get_duration(), p, v, a);
        CHECK( array_eq(p, input.target_position) );
        CHECK( array_eq(v, input.target_velocity) );
        CHECK( array_eq(a, input.target_acceleration) );

        // Case where traj.duration == blocks[1].t_min + blocks[1].brake.duration must not falsely copy p_min
        InputParameter<7> inp2;
        inp2.current_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        inp2.max_velocity = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        inp2.max_acceleration = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
        inp2.max_jerk = {50.0, 50.0, 50.0, 50.0, 50.0, 50.0, 50.0};
        inp2.target_position = {0.5, 1.0, 0.5, 0.5, 0.5, 0.5, 0.5};
        inp2.current_velocity[1] = 3.0;
        inp2.current_acceleration[1] = 5.0;
        inp2.target_velocity[1] = 1.5;

        InputParameter<7> inp2_none = inp2;
        inp2_none.synchronization = Synchronization::None;
        Trajectory<7> t_none;
        CHECK( ruckig.calculate(inp2_none, t_none) == Result::Working );
        const double d1_tmin = t_none.get_independent_min_durations()[1];
        const double d1_brake = t_none.get_profiles()[0][1].brake.duration;
        CHECK( d1_brake > 0.0 );

        inp2.minimum_duration = d1_tmin + d1_brake;
        CHECK( ruckig.calculate(inp2, traj) == Result::Working );
        const auto p1 = traj.get_profiles()[0][1];
        CHECK( p1.t_sum.back() + p1.brake.duration == doctest::Approx(traj.get_duration()) );
        traj.at_time(traj.get_duration(), p, v, a);
        CHECK( p[1] == doctest::Approx(inp2.target_position[1]) );
        CHECK( v[1] == doctest::Approx(inp2.target_velocity[1]) );
    }

    SUBCASE("mixed-per-dof-synchronization-with-blocking-intervals") {
        RuckigThrow<DynamicDOFs> ruckig {7, 0.01};

        for (bool discrete : {false, true}) {
            InputParameter<DynamicDOFs> input {7};
            input.duration_discretization = discrete ? DurationDiscretization::Discrete : DurationDiscretization::Continuous;
            input.per_dof_synchronization = {
                Synchronization::Time, Synchronization::Phase, Synchronization::Phase,
                Synchronization::Time, Synchronization::TimeIfNecessary, Synchronization::Time,
                Synchronization::None
            };
            input.current_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            input.target_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            input.max_velocity = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
            input.max_acceleration = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
            input.max_jerk = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};

            // DoF 0 (Time) has an interior blocking interval; DoF 6 (None) is slower and lands inside it
            input.current_velocity[0] = 1.5;
            input.target_position[0] = 0.1;
            input.target_velocity[0] = 1.5;
            input.target_position[6] = 2.68;

            Trajectory<DynamicDOFs> traj {7};
            CHECK( ruckig.calculate(input, traj) == Result::Working );

            const auto profs = traj.get_profiles()[0];
            const double d0_dur = profs[0].t_sum.back() + profs[0].brake.duration;
            const double d6_dur = profs[6].t_sum.back() + profs[6].brake.duration;
            CHECK( std::abs(d0_dur - d6_dur) > 0.5 );

            std::vector<double> p(7), v(7), a(7);
            traj.at_time(d0_dur, p, v, a);
            CHECK( p[0] == doctest::Approx(input.target_position[0]) );
            CHECK( v[0] == doctest::Approx(input.target_velocity[0]) );
            traj.at_time(d6_dur, p, v, a);
            CHECK( p[6] == doctest::Approx(input.target_position[6]) );
            CHECK( v[6] == doctest::Approx(input.target_velocity[6]) );
        }

        // Blocked None axis with Discrete duration when Time axes have duration inside None's blocking interval
        InputParameter<DynamicDOFs> input {7};
        input.duration_discretization = DurationDiscretization::Discrete;
        input.per_dof_synchronization = {
            Synchronization::Time, Synchronization::Time, Synchronization::Time,
            Synchronization::Time, Synchronization::Time, Synchronization::Time,
            Synchronization::None
        };
        input.current_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.target_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.max_velocity = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        input.max_acceleration = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        input.max_jerk = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        input.target_position[0] = 0.5;
        input.current_velocity[6] = 1.5;
        input.target_position[6] = 0.1;
        input.target_velocity[6] = 1.5;

        Trajectory<DynamicDOFs> traj {7};
        CHECK( ruckig.calculate(input, traj) == Result::Working );
    }

    SUBCASE("phase-synchronization-discrete-duration") {
        RuckigThrow<7> ruckig {0.05};
        InputParameter<7> input;
        input.synchronization = Synchronization::Phase;
        input.duration_discretization = DurationDiscretization::Discrete;
        input.current_position = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        input.max_velocity = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        input.max_acceleration = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
        input.max_jerk = {50.0, 50.0, 50.0, 50.0, 50.0, 50.0, 50.0};
        input.target_position = {1.03, 0.515, -0.206, 0.824, 0.309, -0.721, 0.103};

        Trajectory<7> traj;
        CHECK( ruckig.calculate(input, traj) == Result::Working );
        CHECK( traj.get_duration() == doctest::Approx(0.95) );

        const auto profs = traj.get_profiles()[0];
        for (size_t d = 0; d < 7; ++d) {
            CHECK( profs[d].t_sum.back() == doctest::Approx(0.95) );
            CHECK( array_eq(profs[d].t, profs[0].t) );
        }

        // Also check with collinear non-zero target velocity
        input.target_velocity = {1.03, 0.515, -0.206, 0.824, 0.309, -0.721, 0.103};
        CHECK( ruckig.calculate(input, traj) == Result::Working );
        std::array<double, 7> p, v, a;
        traj.at_time(traj.get_duration(), p, v, a);
        CHECK( array_eq(p, input.target_position) );
        CHECK( array_eq(v, input.target_velocity) );
    }

    SUBCASE("scale-invariance-and-long-duration-7dof") {
        RuckigThrow<7> ruckig {0.001};
        Trajectory<7> traj;
        std::array<double, 7> p, v, a;

        // 1) Tiny physical units (1e-10 scale): unscaled solvers with 1e-8 p_precision collapse to dur=0
        {
            InputParameter<7> tiny_inp;
            for (size_t d = 0; d < 7; ++d) {
                tiny_inp.current_position[d] = 0.0;
                tiny_inp.target_position[d] = (1.0 + 0.25 * static_cast<double>(d)) * 1e-10;
                tiny_inp.max_velocity[d] = 1.0e-10;
                tiny_inp.max_acceleration[d] = 2.0e-10;
                tiny_inp.max_jerk[d] = 5.0e-10;
            }
            CHECK( ruckig.calculate(tiny_inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 2.0 );
            traj.at_time(traj.get_duration(), p, v, a);
            for (size_t d = 0; d < 7; ++d) {
                CHECK( std::abs(p[d] - tiny_inp.target_position[d]) < 1e-18 );
                CHECK( std::abs(v[d]) < 1e-18 );
                CHECK( std::abs(a[d]) < 1e-18 );
            }
        }

        // 2) Large coordinate offset (1e8) + long synchronization duration (1661.174306s) on 7-DoF limits
        {
            InputParameter<7> offset_inp;
            const double off = 1e8;
            offset_inp.current_position = {off - 0.2903873022716225, off - 0.6498390989172581, off + 1.686211601838226, off + 0.3223491121937033, off - 0.4780164899375414, off - 0.480559843166474, off - 1.106547079132457};
            offset_inp.current_velocity = {1.833145498634097, 0.008422697780246046, -1.099328230434123, -0.1020095131787441, 0.7638665095512528, -1.11369430863145, 0.5484904426890984};
            offset_inp.current_acceleration = {-10.16064208209346, 0.4550644977354343, -5.687143631711812, -6.180453734499388, -8.49981965365453, -2.997525711432377, -9.040287683110947};
            offset_inp.target_position = {off + 0.02855314612741355, off - 0.2359239334542912, off - 1.903727944809446, off + 2.285620327015922, off - 1.378028664014519, off + 1.40799464825756, off + 0.4777225375139327};
            offset_inp.target_velocity = {0.0, -0.340476486689403, -0.9983867874268322, -0.08227850658084436, 0.0, 0.0, 0.8749175872779713};
            offset_inp.target_acceleration = {-0.1241671297699685, 0.0, 1.831369862881218, 0.0, 0.0, 4.748943028590096, 4.174029691784328};
            offset_inp.max_velocity = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
            offset_inp.max_acceleration = {15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0};
            offset_inp.max_jerk = {7500.0, 7500.0, 7500.0, 7500.0, 7500.0, 7500.0, 7500.0};
            offset_inp.minimum_duration = 1661.174306;

            CHECK( ruckig.calculate(offset_inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(1661.174306) );
            traj.at_time(traj.get_duration(), p, v, a);
            for (size_t d = 0; d < 7; ++d) {
                CHECK( std::abs(p[d] - offset_inp.target_position[d]) < 1e-4 );
                CHECK( std::abs(v[d] - offset_inp.target_velocity[d]) < 1e-4 );
                CHECK( std::abs(a[d] - offset_inp.target_acceleration[d]) < 1e-3 );
            }
        }

        // 3) Mixed extreme scales (1e6 encoder + 1e-10 nanometer + 1e7 offset axes synchronized together)
        {
            InputParameter<7> mixed_inp;
            mixed_inp.current_position = {0.0, 1e7, 0.0, -5e5, 0.0, 1e6, 0.0};
            mixed_inp.target_position  = {1e-10, 1e7 + 2.5, 5e6, 5e5, 3e-10, 1e6 + 5e-7, -2e-10};
            mixed_inp.max_velocity     = {1e-10, 2.0, 2e6, 5e5, 2e-10, 1e6, 1e-10};
            mixed_inp.max_acceleration = {2e-10, 5.0, 4e6, 1e6, 4e-10, 1e8, 2e-10};
            mixed_inp.max_jerk         = {5e-10, 20.0, 1e7, 2e6, 1e-9, 1e10, 5e-10};

            CHECK( ruckig.calculate(mixed_inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 2.0 );
            traj.at_time(traj.get_duration(), p, v, a);
            for (size_t d = 0; d < 7; ++d) {
                const double dist = std::abs(mixed_inp.target_position[d] - mixed_inp.current_position[d]);
                CHECK( std::abs(p[d] - mixed_inp.target_position[d]) <= std::max(1e-6 * dist, 1e-9) );
                CHECK( std::abs(v[d]) <= std::max(1e-6 * mixed_inp.max_velocity[d], 1e-9) );
                CHECK( std::abs(a[d]) <= std::max(1e-6 * mixed_inp.max_acceleration[d], 1e-9) );
            }
        }
    }
}

TEST_CASE("regression-p0") {
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    SUBCASE("P0-1-step1-valid-profiles-bounds-and-dedup") {
        // Textbook 2nd-order Position (h1==0 duplicate solutions previously overflowed valid_profiles[4])
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.target_position = {0.5};
            inp.target_velocity = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {1.0};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(1.0) );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(0.5) );
            CHECK( v == doctest::Approx(1.0) );
        }

        // 3rd-order Velocity boundary (previously overflowed valid_profiles[4])
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.current_acceleration = {1.0};
            inp.target_velocity = {1e-15};
            inp.target_acceleration = {1.0};
            inp.max_acceleration = {1.0};
            inp.max_jerk = {1.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );

            inp.current_acceleration = {0.0};
            inp.target_velocity = {0.5};
            inp.target_acceleration = {1.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(1.0) );
        }

        // 3rd-order Position COUNT=4 seam duplicate pairs (0,2) and (1,3)
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {-0.4356811046944032};
            inp.current_velocity = {-0.1772506895564112};
            inp.current_acceleration = {4.188829997798765};
            inp.target_position = {-0.2441789908903889};
            inp.target_velocity = {0.9562737579338575};
            inp.target_acceleration = {-1.466708958821289};
            inp.max_velocity = {2.4};
            inp.max_acceleration = {6.5};
            inp.max_jerk = {36.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 0.0 );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(inp.target_position[0]) );
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( a == doctest::Approx(inp.target_acceleration[0]) );

            inp.current_position = {-1.084478010278816};
            inp.current_velocity = {0.2292101867236179};
            inp.current_acceleration = {-6.073844792868623};
            inp.target_position = {-1.263102950065052};
            inp.target_velocity = {-0.9118230372067976};
            inp.target_acceleration = {1.215097866543654};
            inp.max_velocity = {2.2};
            inp.max_acceleration = {6.5};
            inp.max_jerk = {33.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 0.0 );
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(inp.target_position[0]) );
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( a == doctest::Approx(inp.target_acceleration[0]) );
        }
    }

    SUBCASE("P0-2-velocity-limit-uzu-check") {
        // Case A: 1-DOF clean init strictly within limits (checks nodes, interior extrema v_a_zero, and endpoint)
        {
            Ruckig<1> rk {0.004};
            InputParameter<1> inp;
            inp.current_position = {4.348840771740897};
            inp.current_velocity = {0.0};
            inp.current_acceleration = {-0.5559231946654025};
            inp.target_position = {-1.036363255933145};
            inp.target_velocity = {0.701418900605318};
            inp.target_acceleration = {0.3999938729249217};
            inp.max_velocity = {3.480606452161525};
            inp.min_velocity = std::array<double, 1>{-0.426967958102803};
            inp.max_acceleration = {6.143123148355217};
            inp.min_acceleration = std::array<double, 1>{-1.417505192017408};
            inp.max_jerk = {139.6032959275078};
            inp.minimum_duration = 6380.82708461504;

            Trajectory<1> traj;
            CHECK( rk.validate_input<false>(inp, true, true) );
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const auto prof = traj.get_profiles()[0][0];
            for (size_t i = 0; i < 8; ++i) {
                CHECK( prof.v[i] >= (*inp.min_velocity)[0] - 1e-8 );
                CHECK( prof.v[i] <= inp.max_velocity[0] + 1e-8 );
            }
            for (size_t i = 0; i < 7; ++i) {
                if (prof.a[i + 1] * prof.a[i] < 0.0 && prof.j[i] != 0.0) {
                    const double v_ext = prof.v[i] - (prof.a[i] * prof.a[i]) / (2.0 * prof.j[i]);
                    CHECK( v_ext >= (*inp.min_velocity)[0] - 1e-8 );
                    CHECK( v_ext <= inp.max_velocity[0] + 1e-8 );
                }
            }
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(prof.t[0], p, v, a);
            CHECK( v >= (*inp.min_velocity)[0] - 1e-8 );
            CHECK( v <= inp.max_velocity[0] + 1e-8 );
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(inp.target_position[0]) );
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( a == doctest::Approx(inp.target_acceleration[0]) );
        }

        // Case B: 10-DOF mixed sync Discrete (all enabled DoFs checked for velocity bounds, interior extrema & endpoint)
        {
            Ruckig<10> rk {0.1};
            InputParameter<10> inp;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.enabled = {true, true, true, true, false, true, false, true, true, true};
            inp.per_dof_synchronization = std::array<Synchronization, 10>{
                Synchronization::Phase, Synchronization::Time, Synchronization::Phase, Synchronization::Phase,
                Synchronization::Phase, Synchronization::Time, Synchronization::Phase, Synchronization::Time,
                Synchronization::None, Synchronization::TimeIfNecessary
            };
            inp.current_position = {-4.837337283411403, -5.568158854530921, 7.672016366049628, 0.1333778045411771, -2.687965992918389, 3.169076305533546, -1.736109872568669, -1.850130599770219, -5.749847980213798, 4.417694940576998};
            inp.current_velocity = {-13.30907072406328, -4.89961300028026, 6.604854982135029, 40.83937981540051, -0.2533103817296432, 5.198707602342466, -3.584075494365457, 0.0, 0.7478471035539845, -1.502073472609474};
            inp.current_acceleration = {11.8530849228651, 32.10423763261571, -36.2819105538081, -27.73052252849008, 6.675295861027202, 1.120659360475877, -1.041365559181485, -31.66280693824891, -33.64410695632852, 10.10874272419035};
            inp.target_position = {-2.413369093134782, -0.8351393910699656, 1.725637474965364, -2.083647479107565, 6.797736389380869, 0.5382796636779602, -1.44296839248275, -1.895819714678957, -1.170206003039558, 2.564473442638778};
            inp.target_velocity = {0.0, 0.0, -0.04414082463701288, 8.854043259867325, -0.4319442600810232, 8.98539789704351, -1.482120778432651, -2.736067562224244, 2.523493869793502, 0.0};
            inp.target_acceleration = {0.0, 0.4316157612131923, -0.7109423276812147, 1.162381864847624, 0.692533364493522, 0.04094525437654783, 0.0, -1.303059157645633, 0.0, 0.0};
            inp.max_velocity = {7.811520225238781, 0.1090241717500869, 2.59450954418753, 15.91288470056056, 0.4407800249473416, 12.47819505747007, 1.039400263754985, 0.3751665361575725, 3.841458357571809, 14.13636465065603};
            inp.max_acceleration = {9.62672737454603, 33.42448888714611, 0.8299845188004497, 2.681553376436918, 2.952832763180267, 0.3611633444721265, 2.598532552159506, 2.464677296754778, 0.2116340323529346, 6.483120812726104};
            inp.max_jerk = {21.68656018548782, 26.37610844161963, 4.247827197025831, 80.1341111910766, 1.945534847107147, 0.6687962304773506, 0.6322133444647419, 18.44958858003676, 10.72019633571384, 3.355598460423911};
            inp.min_velocity = std::array<double, 10>{-11.34545408409363, -3.083007372472732, -2.491713883737502, -0.1689028996484054, -1.627246168432298, -0.173694173304012, -2.800925041667697, -3.30640486162766, -0.1030738777708516, -11.62341007479283};
            inp.min_acceleration = std::array<double, 10>{-1.246602864403635, -4.16676644235637, -10.80184581736461, -9.265813791761367, -2.199999324235672, -0.2102736471308927, -1.347800067072779, -24.559318050334, -40.76566271505575, -1.676794865037538};
            inp.minimum_duration = 0.0816396;

            Trajectory<10> traj;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const auto profs = traj.get_profiles()[0];
            std::array<double, 10> pe{}, ve{}, ae{};
            traj.at_time(traj.get_duration(), pe, ve, ae);
            for (size_t d = 0; d < 10; ++d) {
                if (!inp.enabled[d]) {
                    continue;
                }
                const auto& pr = profs[d];
                const double j_lim = inp.max_jerk[d];
                const double v_init_max = (pr.a[0] > 0.0) ? (pr.v[0] + (pr.a[0] * pr.a[0]) / (2.0 * j_lim)) : pr.v[0];
                const double v_init_min = (pr.a[0] < 0.0) ? (pr.v[0] - (pr.a[0] * pr.a[0]) / (2.0 * j_lim)) : pr.v[0];
                const double v_upp_01 = std::max(inp.max_velocity[d], v_init_max) + 1e-5;
                const double v_low_01 = std::min((*inp.min_velocity)[d], v_init_min) - 1e-5;
                for (size_t i = 1; i < 7; ++i) {
                    const double lo = (i <= 2) ? v_low_01 : ((*inp.min_velocity)[d] - 1e-5);
                    const double hi = (i <= 2) ? v_upp_01 : (inp.max_velocity[d] + 1e-5);
                    CHECK( pr.v[i] >= lo );
                    CHECK( pr.v[i] <= hi );
                }
                for (size_t i = 0; i < 7; ++i) {
                    if (pr.a[i + 1] * pr.a[i] < 0.0 && pr.j[i] != 0.0) {
                        const double v_ext = pr.v[i] - (pr.a[i] * pr.a[i]) / (2.0 * pr.j[i]);
                        const double lo = (i <= 1) ? v_low_01 : ((*inp.min_velocity)[d] - 1e-5);
                        const double hi = (i <= 1) ? v_upp_01 : (inp.max_velocity[d] + 1e-5);
                        CHECK( v_ext >= lo );
                        CHECK( v_ext <= hi );
                    }
                }
                CHECK( pr.p.back() == doctest::Approx(inp.target_position[d]).epsilon(1e-4) );
                CHECK( pr.v.back() == doctest::Approx(inp.target_velocity[d]).epsilon(1e-4) );
                CHECK( pr.a.back() == doctest::Approx(inp.target_acceleration[d]).epsilon(1e-4) );
            }
        }

        // Case C: Micro-scale (< 1e-8) velocity limit enforcement through scaled path
        {
            Ruckig<1> rk {0.004};
            InputParameter<1> inp;
            const double s = 1e-10;
            inp.current_position = {4.348840771740897 * s};
            inp.current_velocity = {0.0};
            inp.current_acceleration = {-0.5559231946654025 * s};
            inp.target_position = {-1.036363255933145 * s};
            inp.target_velocity = {0.701418900605318 * s};
            inp.target_acceleration = {0.3999938729249217 * s};
            inp.max_velocity = {3.480606452161525 * s};
            inp.min_velocity = std::array<double, 1>{-0.426967958102803 * s};
            inp.max_acceleration = {6.143123148355217 * s};
            inp.min_acceleration = std::array<double, 1>{-1.417505192017408 * s};
            inp.max_jerk = {139.6032959275078 * s};
            inp.minimum_duration = 6380.82708461504;

            Trajectory<1> traj;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const auto prof = traj.get_profiles()[0][0];
            for (size_t i = 0; i < 8; ++i) {
                CHECK( prof.v[i] >= (*inp.min_velocity)[0] - 1e-16 );
                CHECK( prof.v[i] <= inp.max_velocity[0] + 1e-16 );
            }
            CHECK( std::abs(prof.p.back() - inp.target_position[0]) < 1e-15 );
        }
    }

    SUBCASE("P0-3-dynamic-dofs-dimension-validation") {
        Ruckig<DynamicDOFs> rk_nothrow {6, 0.01};
        RuckigThrow<DynamicDOFs> rk_throw {6, 0.01};
        InputParameter<DynamicDOFs> inp3 {3};
        InputParameter<DynamicDOFs> inp6 {6};
        Trajectory<DynamicDOFs> traj3 {3};
        Trajectory<DynamicDOFs> traj6 {6};
        OutputParameter<DynamicDOFs> out6 {6};
        for (size_t d = 0; d < 3; ++d) {
            inp3.current_position[d] = 0.0; inp3.target_position[d] = 1.0;
            inp3.max_velocity[d] = 2.0; inp3.max_acceleration[d] = 5.0; inp3.max_jerk[d] = 20.0;
        }
        for (size_t d = 0; d < 6; ++d) {
            inp6.current_position[d] = 0.0; inp6.target_position[d] = 1.0;
            inp6.max_velocity[d] = 2.0; inp6.max_acceleration[d] = 5.0; inp6.max_jerk[d] = 20.0;
        }

        CHECK( rk_nothrow.update(inp3, out6) == Result::ErrorInvalidInput );
        CHECK( rk_nothrow.calculate(inp3, traj6) == Result::ErrorInvalidInput );
        CHECK( rk_nothrow.calculate(inp6, traj3) == Result::ErrorInvalidInput );
        CHECK_THROWS_AS( rk_throw.calculate(inp3, traj6), RuckigError );
        CHECK_THROWS_AS( rk_throw.calculate(inp6, traj3), RuckigError );

        inp6.min_velocity = std::vector<double>{-1.0, -1.0};
        CHECK_FALSE( inp6.validate<false>() );
        CHECK( rk_nothrow.calculate(inp6, traj6) == Result::ErrorInvalidInput );
        CHECK_THROWS_AS( rk_throw.calculate(inp6, traj6), RuckigError );
    }

    SUBCASE("P0-4-trajectory-at-time-nan") {
        Ruckig<1> rk {0.01};
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_position = {0.0};
        inp.target_position = {1.0};
        inp.max_velocity = {1.0};
        inp.max_acceleration = {2.0};
        inp.max_jerk = {5.0};
        CHECK( rk.calculate(inp, traj) == Result::Working );

        double p {0.0}, v {0.0}, a {0.0}, j {0.0};
        size_t sec {99};
        traj.at_time(nan, p, v, a);
        CHECK( std::isnan(p) );
        CHECK( std::isnan(v) );
        CHECK( std::isnan(a) );

        traj.at_time(nan, p, v, a, j, sec);
        CHECK( std::isnan(p) );
        CHECK( std::isnan(v) );
        CHECK( std::isnan(a) );
        CHECK( std::isnan(j) );
        CHECK( sec == 0 );
    }
}

TEST_CASE("regression-p1-solver-and-brake") {
    const double inf = std::numeric_limits<double>::infinity();

    SUBCASE("P1-1-dof1-shortcut-disabled-and-max-duration") {
        // Fresh Ruckig<1> with enabled={false}
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            inp.enabled = {false};
            inp.current_position = {5.0};
            inp.current_velocity = {1.0};
            inp.current_acceleration = {0.2};
            inp.target_position = {-3.0};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {5.0};
            inp.max_jerk = {20.0};

            Trajectory<1> traj;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == 0.0 );
            CHECK( traj.get_independent_min_durations()[0] == 0.0 );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(0.0, p, v, a);
            CHECK( p == doctest::Approx(5.0) );
            CHECK( v == doctest::Approx(1.0) );
            CHECK( a == doctest::Approx(0.2) );

            OutputParameter<1> out;
            CHECK( rk.update(inp, out) == Result::Finished );
            CHECK( out.new_position[0] == doctest::Approx(5.01001) );
        }

        // Reused Ruckig<DynamicDOFs>(1) disabled does not leak previous trajectory
        {
            Ruckig<DynamicDOFs> rk {1, 0.01};
            InputParameter<DynamicDOFs> inp {1};
            Trajectory<DynamicDOFs> traj {1};
            inp.current_position = {0.0};
            inp.target_position = {10.0};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {5.0};
            inp.max_jerk = {20.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );

            inp.enabled = {false};
            inp.current_position = {-2.5};
            inp.current_velocity = {0.15};
            inp.current_acceleration = {-0.05};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == 0.0 );
            CHECK( traj.get_independent_min_durations()[0] == 0.0 );
            std::vector<double> p(1, 0.0), v(1, 0.0), a(1, 0.0);
            traj.at_time(0.0, p, v, a);
            CHECK( p[0] == doctest::Approx(-2.5) );
            CHECK( v[0] == doctest::Approx(0.15) );
            CHECK( a[0] == doctest::Approx(-0.05) );
            std::vector<Bound> ext(1);
            traj.get_position_extrema(ext);
            CHECK( ext[0].min == doctest::Approx(-2.5) );
            CHECK( ext[0].max == doctest::Approx(-2.5) );
        }

        // DOFs==1 Continuous enforces >7600s ErrorTrajectoryDuration consistently with DOFs>=2
        {
            Ruckig<1> rk1 {0.01};
            InputParameter<1> inp1;
            Trajectory<1> traj1;
            inp1.current_position = {0.0};
            inp1.target_position = {8000.0};
            inp1.max_velocity = {1.0};
            inp1.max_acceleration = {10.0};
            inp1.max_jerk = {100.0};
            CHECK( rk1.calculate(inp1, traj1) == Result::ErrorTrajectoryDuration );
        }

        // Multi-DOF (4-DOF & 10-DOF) disabled cleanup leaves no stale brake/profile/min-duration state
        {
            Ruckig<10> rk10 {0.01};
            InputParameter<10> inp10;
            Trajectory<10> traj10;
            for (size_t d = 0; d < 10; ++d) {
                inp10.current_position[d] = 0.0;
                inp10.current_velocity[d] = 10.0; // triggers brake on all 10 axes
                inp10.target_position[d] = 15.0;
                inp10.max_velocity[d] = 2.0;
                inp10.max_acceleration[d] = 5.0;
                inp10.max_jerk[d] = 20.0;
            }
            CHECK( rk10.calculate(inp10, traj10) == Result::Working );
            for (size_t d = 0; d < 10; ++d) {
                CHECK( traj10.get_profiles()[0][d].brake.duration > 0.5 );
            }

            // Disable even DoFs with fresh initial states
            for (size_t d = 0; d < 10; ++d) {
                if (d % 2 == 0) {
                    inp10.enabled[d] = false;
                    inp10.current_position[d] = -3.0 - static_cast<double>(d);
                    inp10.current_velocity[d] = 0.2;
                    inp10.current_acceleration[d] = -0.1;
                } else {
                    inp10.current_velocity[d] = 0.0;
                    inp10.target_position[d] = 1.0;
                }
            }
            CHECK( rk10.calculate(inp10, traj10) == Result::Working );
            const double dur = traj10.get_duration();
            std::array<double, 10> p0{}, v0{}, a0{}, pe{}, ve{}, ae{};
            traj10.at_time(0.0, p0, v0, a0);
            traj10.at_time(dur, pe, ve, ae);
            for (size_t d = 0; d < 10; d += 2) {
                CHECK( traj10.get_independent_min_durations()[d] == 0.0 );
                CHECK( traj10.get_profiles()[0][d].brake.duration == 0.0 );
                CHECK( traj10.get_profiles()[0][d].accel.duration == 0.0 );
                CHECK( p0[d] == doctest::Approx(inp10.current_position[d]) );
                CHECK( v0[d] == doctest::Approx(0.2) );
                CHECK( a0[d] == doctest::Approx(-0.1) );
                CHECK( pe[d] == doctest::Approx(inp10.current_position[d] + 0.2 * dur - 0.05 * dur * dur) );
            }
        }
    }

    SUBCASE("P1-2-first-order-position-clears-stale-brake") {
        Ruckig<1> rk {0.01};
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_position = {0.0};
        inp.current_velocity = {10.0};
        inp.target_position = {5.0};
        inp.max_velocity = {2.0};
        inp.max_acceleration = {5.0};
        inp.max_jerk = {20.0};
        CHECK( rk.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_profiles()[0][0].brake.duration > 0.5 );

        inp.current_position = {0.0};
        inp.current_velocity = {0.0};
        inp.target_position = {2.0};
        inp.max_velocity = {2.0};
        inp.max_acceleration = {inf};
        inp.max_jerk = {inf};
        CHECK( rk.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_duration() == doctest::Approx(1.0) );
        CHECK( traj.get_profiles()[0][0].brake.duration == 0.0 );
        double p {0.0}, v {0.0}, a {0.0};
        traj.at_time(0.5, p, v, a);
        CHECK( p == doctest::Approx(1.0) );
        CHECK( v == doctest::Approx(2.0) );
    }

    SUBCASE("P1-3-brake-adaptive-eps-and-high-jerk-velocity-brake") {
        // Case A: Pos3 2-DOF long brake
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.current_position = {3.5577240877670491, 0.0};
            inp.current_velocity = {0.24752559889978154, 0.0};
            inp.current_acceleration = {-3.1809463133844793, 0.0};
            inp.target_position = {-363270.96088298631, 1.0};
            inp.max_velocity = {3.9332607813823044, 1.0};
            inp.max_acceleration = {0.24777996204729774, 1.0};
            inp.max_jerk = {0.013160671361686639, 1.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 0.0 );
            CHECK( std::abs(traj.get_profiles()[0][0].a[0]) <= inp.max_acceleration[0] );
            std::array<double, 2> pe{}, ve{}, ae{};
            traj.at_time(traj.get_duration(), pe, ve, ae);
            CHECK( pe[0] == doctest::Approx(inp.target_position[0]).epsilon(1e-5) );
            CHECK( pe[1] == doctest::Approx(inp.target_position[1]) );
            CHECK( std::abs(ve[0]) < 1e-4 );
            CHECK( std::abs(ae[0]) < 1e-4 );
        }

        // Case B: Vel3 1-DOF long brake
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.current_velocity = {0.0};
            inp.current_acceleration = {3.0662191320984635};
            inp.target_velocity = {364.13390021837427};
            inp.target_acceleration = {0.0};
            inp.max_acceleration = {0.50599973333597459};
            inp.max_jerk = {0.01333188806381071};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 0.0 );
            CHECK( traj.get_profiles()[0][0].a[0] <= inp.max_acceleration[0] );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( std::abs(a - inp.target_acceleration[0]) < 1e-6 );
        }

        // Case C: High-jerk velocity_brake does not overshoot vMax after brake
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {1000.0};
            inp.current_acceleration = {0.0};
            inp.target_position = {50000.0};
            inp.target_velocity = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {1e8};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_profiles()[0][0].v[0] <= 1.0 + 1e-9 );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(inp.target_position[0]).epsilon(1e-5) );
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( std::abs(a) < 1e-5 );
        }
    }

    SUBCASE("P1-4-step2-acc1-vel-boundary-deadzone") {
        // Case A: 1-DOF exact boundary minimum_duration = 2.078
        {
            Ruckig<1> rk {0.002};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.526801371628794};
            inp.current_velocity = {-1.533586557344276};
            inp.current_acceleration = {4.621040355360886};
            inp.target_position = {-1.432574336133445};
            inp.target_velocity = {0.5427874813348414};
            inp.target_acceleration = {-2.272839470078173};
            inp.max_velocity = {2.2};
            inp.max_acceleration = {6.0};
            inp.max_jerk = {33.0};
            inp.minimum_duration = 2.078;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(inp.target_position[0]) );
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( a == doctest::Approx(inp.target_acceleration[0]) );
        }

        // Case B: 6-DOF Discrete (dt=0.002)
        {
            Ruckig<6> rk {0.002};
            InputParameter<6> inp;
            Trajectory<6> traj;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.current_position = {-0.5165415298279956, 2.180544503940303, -1.046636259374886, 1.172547277523813, 0.526801371628794, -0.2698041831775468};
            inp.current_velocity = {-0.1923203056840955, 0.809077150275156, -0.9164489972220933, 0.3905721697639279, -1.533586557344276, -1.903053053694665};
            inp.current_acceleration = {6.0, -4.520884505198222, 7.0, -0.9055122017016162, 4.621040355360886, 5.364150203069372};
            inp.target_position = {0.5591535181010521, -0.6039537040620226, -0.7018862960381438, 1.89388201532593, -1.432574336133445, 1.541996817831123};
            inp.target_velocity = {-0.925226338032334, 0.7518734553572564, 0.8155190742197443, 0.1248494422725914, 0.5427874813348414, 0.8698796933052286};
            inp.target_acceleration = {-2.000449955253587, -0.9418360454857576, -2.797512254904031, 2.372407400349796, -2.272839470078173, 0.1180652107697464};
            inp.max_velocity = {2.0, 2.2, 2.4, 2.0, 2.2, 2.4};
            inp.max_acceleration = {6.0, 6.5, 7.0, 7.5, 6.0, 6.5};
            inp.max_jerk = {30.0, 33.0, 36.0, 30.0, 33.0, 36.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const double dur = traj.get_duration();
            CHECK( std::abs(dur - std::round(dur / 0.002) * 0.002) < 1e-12 );
            std::array<double, 6> p{}, v{}, a{};
            traj.at_time(dur, p, v, a);
            CHECK( array_eq(p, inp.target_position) );
            CHECK( array_eq(v, inp.target_velocity) );
            CHECK( array_eq(a, inp.target_acceleration) );
        }

        // Case C: 7-DOF Continuous
        {
            Ruckig<7> rk {0.01};
            InputParameter<7> inp;
            Trajectory<7> traj;
            inp.current_position = {-1.238529765059496, 1.61558035983511, 1.825479346031685, 0.8713860303467542, -0.7031973198323788, -2.001387723583743, -0.1867158335765106};
            inp.current_velocity = {-0.3504019109981127, 0.9200322717456793, -1.381509345624789, -2.163734632962327, 0.2307607076839018, -3.076250817554216, -0.06481588587805509};
            inp.current_acceleration = {1.949351826479139, 0.9181654013780371, 1.854657524346274, 3.385924727216294, 2.114324796467733, -0.5897360778469101, -4.405917932429642};
            inp.target_position = {1.596485306170367, 1.586470870231479, -0.7016418517722716, 0.9889144932838301, 0.1084045818135011, -0.2808759381564743, 0.983367305461798};
            inp.target_velocity = {-0.01463006532959699, -0.6523084447021757, 0.7995399999273831, 0.2740814882605649, 0.9891929636140956, -0.6718727776547421, 0.2848419717590613};
            inp.target_acceleration = {1.453295898401382, -1.909498360848446, 0.2600243904327561, -0.006410876740373661, -1.249544001257902, -2.017052434458242, -1.176431669326928};
            inp.max_velocity = {2.0, 2.2, 2.4, 2.0, 2.2, 2.4, 2.0};
            inp.max_acceleration = {6.0, 6.5, 7.0, 7.5, 6.0, 6.5, 7.0};
            inp.max_jerk = {30.0, 33.0, 36.0, 30.0, 33.0, 36.0, 30.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<double, 7> p{}, v{}, a{};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( array_eq(p, inp.target_position) );
            CHECK( array_eq(v, inp.target_velocity) );
            CHECK( array_eq(a, inp.target_acceleration) );
        }
    }

    SUBCASE("P1-5-step1-t0-zero-ulp-duration-jump") {
        // Case A: Position step-through at t = 0.304s
        {
            Ruckig<1> rk {0.002};
            InputParameter<1> inp;
            Trajectory<1> t0, tk;
            inp.current_position = {0.0};
            inp.target_position = {1.4};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {7.0};
            inp.max_jerk = {30.0};
            CHECK( rk.calculate(inp, t0) == Result::Working );

            const double t_sample = 152 * 0.002;
            InputParameter<1> sinp = inp;
            t0.at_time(t_sample, sinp.current_position, sinp.current_velocity, sinp.current_acceleration);
            CHECK( rk.calculate(sinp, tk) == Result::Working );
            CHECK( tk.get_duration() == doctest::Approx(t0.get_duration() - t_sample) );
        }

        // Case B: Velocity 1-DOF step-through on segment t[2]
        {
            Ruckig<1> rk {0.004};
            InputParameter<1> inp;
            Trajectory<1> tk, tk_eps;
            inp.control_interface = ControlInterface::Velocity;
            inp.current_position = {0.0};
            inp.current_velocity = {1.0684115280213189};
            inp.current_acceleration = {-0.22774667797505366};
            inp.target_velocity = {1.0075933884151347};
            inp.target_acceleration = {-1.9237871310775863};
            inp.max_acceleration = {6.0};
            inp.max_jerk = {30.0};
            CHECK( rk.calculate(inp, tk) == Result::Working );
            inp.current_velocity[0] += 1e-15;
            CHECK( rk.calculate(inp, tk_eps) == Result::Working );
            CHECK( std::abs(tk.get_duration() - tk_eps.get_duration()) < 1e-6 );
        }

        // Case C: sqrt 1-ULP amplification at small t_acc0 (previously jumped +0.40s)
        {
            Ruckig<1> rk {0.002};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.5236410258723174};
            inp.current_velocity = {std::nextafter(1.999998067061144, 3.0)};
            inp.current_acceleration = {0.01076923076923109};
            inp.target_position = {1.85};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {6.5};
            inp.max_jerk = {30.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.9253589743589745) );
        }
    }

    SUBCASE("P1-6-strong-brake-step2-and-endpoint-precision") {
        // Strong velocity_brake followed by Discrete & 2-DOF Continuous sync
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.5974753402809183};
            inp.current_velocity = {0.0};
            inp.current_acceleration = {-31.20847994609564};
            inp.target_position = {-0.7027115887347352};
            inp.target_velocity = {0.1185085615430479};
            inp.target_acceleration = {0.0};
            inp.max_velocity = {0.1669949213530536};
            inp.max_acceleration = {17.08339547752676};
            inp.max_jerk = {5.414172824418942};

            CHECK( rk.calculate(inp, traj) == Result::Working );
            const double t_cont = traj.get_duration();
            inp.duration_discretization = DurationDiscretization::Discrete;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            double p1 {0.0}, v1 {0.0}, a1 {0.0};
            traj.at_time(traj.get_duration(), p1, v1, a1);
            CHECK( std::abs(p1 - inp.target_position[0]) < 1e-5 );
            CHECK( std::abs(v1 - inp.target_velocity[0]) < 1e-5 );
            CHECK( std::abs(a1 - inp.target_acceleration[0]) < 1e-5 );

            Ruckig<2> rk2 {0.001};
            InputParameter<2> inp2;
            Trajectory<2> traj2;
            inp2.current_position = {inp.current_position[0], 0.0};
            inp2.current_velocity = {inp.current_velocity[0], 0.0};
            inp2.current_acceleration = {inp.current_acceleration[0], 0.0};
            inp2.target_position = {inp.target_position[0], t_cont + 0.01};
            inp2.target_velocity = {inp.target_velocity[0], 0.0};
            inp2.target_acceleration = {inp.target_acceleration[0], 0.0};
            inp2.max_velocity = {inp.max_velocity[0], 1.0};
            inp2.max_acceleration = {inp.max_acceleration[0], inf};
            inp2.max_jerk = {inp.max_jerk[0], inf};
            CHECK( rk2.calculate(inp2, traj2) == Result::Working );
            std::array<double, 2> p2{}, v2{}, a2{};
            traj2.at_time(traj2.get_duration(), p2, v2, a2);
            CHECK( std::abs(p2[0] - inp2.target_position[0]) < 1e-5 );
            CHECK( std::abs(p2[1] - inp2.target_position[1]) < 1e-5 );
            CHECK( std::abs(v2[0] - inp2.target_velocity[0]) < 1e-5 );
            CHECK( std::abs(a2[0] - inp2.target_acceleration[0]) < 1e-5 );
        }

        // Large braking excursion endpoint precision (repro_09)
        {
            Ruckig<1> rk {0.004};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {-5.717133425869306};
            inp.current_velocity = {0.06193213400148398};
            inp.current_acceleration = {29.8077803161707};
            inp.target_position = {0.9296099348733874};
            inp.target_velocity = {-0.0601984152326997};
            inp.target_acceleration = {0.0};
            inp.max_velocity = {0.1323007968431549};
            inp.max_acceleration = {26.04358610795009};
            inp.max_jerk = {10.2511800711154};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            inp.minimum_duration = traj.get_duration() + 0.0044;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( std::abs(p - inp.target_position[0]) < 1e-6 );
        }
    }
}

TEST_CASE("regression-p1-sync-and-api") {
    const double inf = std::numeric_limits<double>::infinity();

    SUBCASE("P1-7-discretize-duration-exact-decimal-multiple") {
        // Exact 0.3s @ dt=0.1 with zero-limits across Time and None (1-DOF & 7-DOF)
        for (bool use_none : {false, true}) {
            Ruckig<7> rk {0.1};
            InputParameter<7> inp;
            Trajectory<7> traj;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.synchronization = use_none ? Synchronization::None : Synchronization::Time;
            for (size_t d = 0; d < 7; ++d) {
                inp.current_position[d] = 0.0;
                inp.target_position[d] = (d == 0) ? 0.3 : 0.01;
                inp.current_velocity[d] = (d == 0) ? 1.0 : 0.0;
                inp.target_velocity[d] = (d == 0) ? 1.0 : 0.0;
                inp.max_velocity[d] = 2.0;
                inp.max_acceleration[d] = (d == 0) ? 0.0 : 50.0;
                inp.max_jerk[d] = (d == 0) ? 0.0 : 5000.0;
            }
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.3) );
        }

        // 1kHz exact decimal multiples (0.009, 0.013, 0.018, 0.026, 0.036)
        Ruckig<1> rk {0.001};
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.duration_discretization = DurationDiscretization::Discrete;
        inp.current_position = {0.0};
        inp.current_velocity = {1.0};
        inp.target_velocity = {1.0};
        inp.max_velocity = {2.0};
        inp.max_acceleration = {0.0};
        inp.max_jerk = {0.0};
        for (double dist : {0.009, 0.013, 0.018, 0.026, 0.036}) {
            inp.target_position = {dist};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(dist) );
        }
    }

    SUBCASE("P1-8-discrete-update-exact-multiple-no-extra-tick") {
        // Case A: 100Hz k=10 finishes on tick 10 without overshoot
        {
            Ruckig<6> rk {0.01};
            InputParameter<6> inp;
            OutputParameter<6> out;
            inp.duration_discretization = DurationDiscretization::Discrete;
            for (size_t d = 0; d < 6; ++d) {
                inp.current_position[d] = 0.0;
                inp.current_velocity[d] = 1.0;
                inp.target_position[d] = 0.10;
                inp.target_velocity[d] = 1.0;
                inp.max_velocity[d] = 5.0;
                inp.max_acceleration[d] = 20.0;
                inp.max_jerk[d] = 200.0;
            }
            int ticks = 0;
            Result res = Result::Working;
            while (ticks < 20) {
                res = rk.update(inp, out);
                ++ticks;
                if (res != Result::Working) {
                    break;
                }
                out.pass_to_input(inp);
            }
            CHECK( res == Result::Finished );
            CHECK( ticks == 10 );
            CHECK( out.new_position[0] == doctest::Approx(0.10) );
        }

        // Case B: Binary-exact dt=0.0625 k=6 finishes on tick 6 without pos/vel overshoot
        {
            Ruckig<6> rk {0.0625};
            InputParameter<6> inp;
            OutputParameter<6> out;
            inp.duration_discretization = DurationDiscretization::Discrete;
            for (size_t d = 0; d < 6; ++d) {
                inp.current_position[d] = 0.0;
                inp.current_velocity[d] = 1.0;
                inp.target_position[d] = 0.5;
                inp.target_velocity[d] = 1.5;
                inp.target_acceleration[d] = 2.0;
                inp.max_velocity[d] = 2.0;
                inp.max_acceleration[d] = 5.0;
                inp.max_jerk[d] = 50.0;
            }
            int ticks = 0;
            Result res = Result::Working;
            while (ticks < 20) {
                res = rk.update(inp, out);
                ++ticks;
                if (res != Result::Working) {
                    break;
                }
                out.pass_to_input(inp);
            }
            CHECK( res == Result::Finished );
            CHECK( ticks == 6 );
            CHECK( out.new_position[0] == doctest::Approx(0.5) );
            CHECK( out.new_velocity[0] == doctest::Approx(1.5) );
        }

        // Case C: 1kHz k=1 finishes on tick 1
        {
            Ruckig<6> rk {0.001};
            InputParameter<6> inp;
            OutputParameter<6> out;
            inp.duration_discretization = DurationDiscretization::Discrete;
            for (size_t d = 0; d < 6; ++d) {
                inp.current_position[d] = 0.0;
                inp.current_velocity[d] = 1.0;
                inp.target_position[d] = 0.001;
                inp.target_velocity[d] = 1.0;
                inp.max_velocity[d] = 5.0;
                inp.max_acceleration[d] = 20.0;
                inp.max_jerk[d] = 200.0;
            }
            CHECK( rk.update(inp, out) == Result::Finished );
            CHECK( out.new_position[0] == doctest::Approx(0.001) );
        }
    }

    SUBCASE("P1-9-zero-limits-all-orders") {
        Ruckig<1> rk {0.01};
        Trajectory<1> traj;

        // 1st-order Position feasible p0==pf with max_velocity=0
        {
            InputParameter<1> inp;
            inp.current_position = {0.0};
            inp.target_position = {0.0};
            inp.max_velocity = {0.0};
            inp.max_acceleration = {inf};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == 0.0 );
        }

        // 1/2/3-order Position infeasible max_velocity=0 & min_velocity=0 return ErrorZeroLimits
        for (int ord : {1, 2, 3}) {
            InputParameter<1> inp;
            inp.current_position = {0.0};
            inp.target_position = {1.0};
            inp.max_velocity = {0.0};
            inp.max_acceleration = (ord >= 2) ? std::array<double, 1>{5.0} : std::array<double, 1>{inf};
            inp.max_jerk = (ord == 3) ? std::array<double, 1>{20.0} : std::array<double, 1>{inf};
            CHECK( rk.calculate(inp, traj) == Result::ErrorZeroLimits );
        }
        {
            InputParameter<1> inp;
            inp.current_position = {0.0};
            inp.target_position = {-1.0};
            inp.max_velocity = {2.0};
            inp.min_velocity = std::array<double, 1>{0.0};
            inp.max_acceleration = {5.0};
            inp.max_jerk = {20.0};
            CHECK( rk.calculate(inp, traj) == Result::ErrorZeroLimits );
        }

        // 2nd-order Position feasible aMax=0 constant velocity
        {
            InputParameter<1> inp;
            inp.current_position = {0.0};
            inp.current_velocity = {0.5};
            inp.target_position = {1.0};
            inp.target_velocity = {0.5};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {0.0};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(2.0) );
        }

        // 2nd-order Velocity feasible vd==0 with min_acceleration=0
        {
            Ruckig<6> rk6 {0.01};
            InputParameter<6> inp6;
            Trajectory<6> traj6;
            inp6.control_interface = ControlInterface::Velocity;
            inp6.current_velocity = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
            inp6.target_velocity = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
            inp6.max_acceleration = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
            inp6.min_acceleration = std::array<double, 6>{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            inp6.max_jerk = {inf, inf, inf, inf, inf, inf};
            CHECK( rk6.calculate(inp6, traj6) == Result::Working );
            CHECK( traj6.get_duration() == 0.0 );
        }
    }

    SUBCASE("P1-10-mixed-phase-velocity-isolation-and-time-phase-anchor") {
        // Mixed Position + Velocity under Phase must ignore Velocity target_position
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inpA;
            inpA.per_dof_control_interface = std::array<ControlInterface, 2>{ControlInterface::Position, ControlInterface::Velocity};
            inpA.synchronization = Synchronization::Phase;
            inpA.current_position = {0.0, 0.0};
            inpA.current_velocity = {1.0, 1.0};
            inpA.target_position = {1.0, 0.0};
            inpA.target_velocity = {2.0, 2.0};
            inpA.max_velocity = {3.0, 3.0};
            inpA.max_acceleration = {5.0, 5.0};
            inpA.max_jerk = {20.0, 20.0};

            InputParameter<2> inpB = inpA;
            inpB.target_position[1] = 1.0;

            Trajectory<2> tA, tB;
            CHECK( rk.calculate(inpA, tA) == Result::Working );
            CHECK( rk.calculate(inpB, tB) == Result::Working );
            std::array<double, 2> pA{}, vA{}, aA{}, pB{}, vB{}, aB{};
            tA.at_time(0.5 * tA.get_duration(), pA, vA, aA);
            tB.at_time(0.5 * tB.get_duration(), pB, vB, aB);
            CHECK( vA[1] == doctest::Approx(vB[1]) );
            CHECK( aA[1] == doctest::Approx(aB[1]) );
        }

        // Mixed Time (limiting) + Phase: collinear Phase subset synchronizes phase internally
        {
            Ruckig<3> rk {0.01};
            InputParameter<3> inp;
            Trajectory<3> traj;
            inp.per_dof_synchronization = std::array<Synchronization, 3>{Synchronization::Time, Synchronization::Phase, Synchronization::Phase};
            inp.current_position = {0.0, 0.0, 0.0};
            inp.target_position = {10.0, 1.0, 2.0};
            inp.current_velocity = {1.5, 0.0, 0.0};
            inp.max_velocity = {2.0, 5.0, 5.0};
            inp.max_acceleration = {2.0, 10.0, 10.0};
            inp.max_jerk = {5.0, 50.0, 50.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const auto profs = traj.get_profiles()[0];
            CHECK( array_eq(profs[1].t, profs[2].t) );
        }

        // Mixed 3rd-order + 2nd-order Position under Phase falls back cleanly to exact Time sync
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::Phase;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {10.0, 5.0};
            inp.max_velocity = {2.0, 2.0};
            inp.max_acceleration = {1.0, 5.0};
            inp.max_jerk = {2.0, inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<double, 2> p{}, v{}, a{};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( array_eq(p, inp.target_position) );
            CHECK( array_eq(v, inp.target_velocity) );
        }
    }

    SUBCASE("P1-11-auxiliary-geometry-apis") {
        // get_position_extrema: 2nd-order quadratic extremum (j==0, a!=0)
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {2.0};
            inp.target_position = {0.0};
            inp.max_velocity = {5.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<Bound, 1> ext{};
            traj.get_position_extrema(ext);
            CHECK( ext[0].min == doctest::Approx(0.0) );
            CHECK( ext[0].max == doctest::Approx(1.0) );
            CHECK( ext[0].t_max == doctest::Approx(1.0) );
        }

        // get_position_extrema: 3rd-order constant-acceleration reversal & brake.t[0]==0, brake.t[1]>0
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {5.0};
            inp.current_acceleration = {0.0};
            inp.target_position = {0.0};
            inp.max_velocity = {10.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {100.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<Bound, 1> ext{};
            traj.get_position_extrema(ext);
            CHECK( ext[0].max == doctest::Approx(6.3).epsilon(1e-3) );

            inp.current_velocity = {5.0};
            inp.current_acceleration = {-10.0};
            inp.target_position = {5.0};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {50.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_profiles()[0][0].brake.t[0] == 0.0 );
            CHECK( traj.get_profiles()[0][0].brake.t[1] > 0.0 );
            traj.get_position_extrema(ext);
            CHECK( ext[0].min == doctest::Approx(0.0) );
            CHECK( ext[0].max == doctest::Approx(5.0) );
        }

        // get_position_extrema: Velocity Step1 sets pf (no stale leakage from prior Position trajectory)
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {-999.0};
            inp.max_velocity = {100.0};
            inp.max_acceleration = {100.0};
            inp.max_jerk = {1000.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );

            inp.control_interface = ControlInterface::Velocity;
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.target_velocity = {10.0};
            inp.max_acceleration = {5.0};
            inp.max_jerk = {10.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            double pe {0.0}, ve {0.0}, ae {0.0};
            traj.at_time(traj.get_duration(), pe, ve, ae);
            std::array<Bound, 1> ext{};
            traj.get_position_extrema(ext);
            CHECK( ext[0].min == doctest::Approx(0.0) );
            CHECK( ext[0].max == doctest::Approx(pe) );
        }

        // get_first_time_at_position: includes brake segment & 2nd-order endpoint (t[6]==0)
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {6.0};
            inp.target_position = {10.0};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {5.0};
            inp.max_jerk = {20.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const double bdur = traj.get_profiles()[0][0].brake.duration;
            double p_mid {0.0}, v_tmp {0.0}, a_tmp {0.0};
            traj.at_time(0.5 * bdur, p_mid, v_tmp, a_tmp);
            const auto t_brake = traj.get_first_time_at_position(0, p_mid);
            REQUIRE( t_brake.has_value() );
            CHECK( *t_brake == doctest::Approx(0.5 * bdur) );

            const auto t_post = traj.get_first_time_at_position(0, 8.0);
            REQUIRE( t_post.has_value() );
            double p_check {0.0};
            traj.at_time(*t_post, p_check, v_tmp, a_tmp);
            CHECK( p_check == doctest::Approx(8.0) );

            // 2nd-order endpoint pf with t[6]==0
            inp.current_velocity = {0.0};
            inp.target_position = {0.274};
            inp.max_velocity = {1.3};
            inp.max_acceleration = {2.7};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const auto t_end = traj.get_first_time_at_position(0, 0.274);
            REQUIRE( t_end.has_value() );
            CHECK( *t_end == doctest::Approx(traj.get_duration()) );
        }

        // filter_intermediate_positions: stationary axis (off-line kept, collinear filtered), all-stationary, NaN/neg/inf/microscale thresholds
        {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {10.0, 0.0};
            inp.intermediate_positions = {{5.0, 100.0}};
            CHECK( rk.filter_intermediate_positions(inp, {0.01, 0.01}).size() == 1 );

            // Stationary axis + truly collinear intermediate waypoint -> filtered out
            inp.intermediate_positions = {{5.0, 0.0}};
            CHECK( rk.filter_intermediate_positions(inp, {0.01, 0.01}).empty() );

            // All-stationary segment: coincident waypoint filtered, displaced waypoint kept
            inp.current_position = {3.0, -4.0};
            inp.target_position = {3.0, -4.0};
            inp.intermediate_positions = {{3.0, -4.0}};
            CHECK( rk.filter_intermediate_positions(inp, {0.01, 0.01}).empty() );
            inp.intermediate_positions = {{3.0, -3.5}};
            CHECK( rk.filter_intermediate_positions(inp, {0.01, 0.01}).size() == 1 );

            // NaN / negative threshold preserves waypoints safely; +inf filters collinear/off-line; microscale 1e-16 collinear filtered
            inp.current_position = {0.0, 0.0};
            inp.target_position = {10.0, 0.0};
            inp.intermediate_positions = {{5.0, 100.0}};
            CHECK( rk.filter_intermediate_positions(inp, {nan, 0.01}).size() == 1 );
            CHECK( rk.filter_intermediate_positions(inp, {-1.0, 0.01}).size() == 1 );
            CHECK( rk.filter_intermediate_positions(inp, {inf, inf}).empty() );

            inp.current_position = {0.0, 0.0};
            inp.target_position = {2e-16, 0.0};
            inp.intermediate_positions = {{1e-16, 0.0}};
            CHECK( rk.filter_intermediate_positions(inp, {1e-18, 1e-18}).empty() );
        }
    }

    SUBCASE("P1-12-solve-quart-monic-double-and-quadruple-roots") {
        // (x - r1)^2 * (x - r2)^2 and (x - r)^2 * ((x - s)^2 + 1) with tightened tolerance (1e-6)
        for (int k = 1; k <= 10; ++k) {
            const double r1 = 1.0 + 0.37 * k;
            const double r2 = 2.0 + 0.73 * k;
            const double a = -2.0 * (r1 + r2);
            const double b = r1 * r1 + 4.0 * r1 * r2 + r2 * r2;
            const double c = -2.0 * r1 * r2 * (r1 + r2);
            const double d = r1 * r1 * r2 * r2;
            bool got_r1 {false}, got_r2 {false};
            for (const double x : roots::solve_quart_monic(a, b, c, d)) {
                if (std::abs(x - r1) < 1e-6) got_r1 = true;
                if (std::abs(x - r2) < 1e-6) got_r2 = true;
            }
            CHECK( got_r1 );
            CHECK( got_r2 );
        }
        for (int k = 1; k <= 10; ++k) {
            const double r = 1.0 + 0.41 * k;
            const double s = 0.5 + 0.19 * k;
            const double a = -2.0 * (r + s);
            const double b = r * r + 4.0 * r * s + s * s + 1.0;
            const double c = -2.0 * r * (s * s + 1.0) - 2.0 * s * r * r;
            const double d = r * r * (s * s + 1.0);
            bool got_r {false};
            for (const double x : roots::solve_quart_monic(a, b, c, d)) {
                if (std::abs(x - r) < 1e-6) got_r = true;
            }
            CHECK( got_r );
        }
        // Scale-invariant quadruple roots (x - r)^4 across 11 orders of magnitude
        for (const double r : {1e-5, 1e-2, 1.37, 1e3, 1e6}) {
            const double a = -4.0 * r;
            const double b = 6.0 * r * r;
            const double c = -4.0 * r * r * r;
            const double d = r * r * r * r;
            bool got_r {false};
            for (const double x : roots::solve_quart_monic(a, b, c, d)) {
                if (std::abs(x - r) <= 1e-6 * r) got_r = true;
            }
            CHECK( got_r );
        }
    }
}

TEST_CASE("regression-p2") {
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    SUBCASE("P2-1-phase-collinear-nonzero-origin-tolerance") {
        Ruckig<6> rk {0.001};
        InputParameter<6> inp;
        Trajectory<6> traj;
        inp.synchronization = Synchronization::Phase;
        const std::array<double, 6> p0 = {8.5, -4.7, 3.3, -6.1, 2.9, -5.4};
        const std::array<double, 6> dir = {1.0, 0.4, -0.7, 0.3, -0.5, 0.2};
        for (size_t d = 0; d < 6; ++d) {
            inp.current_position[d] = p0[d];
            inp.target_position[d] = p0[d] + 0.2 * dir[d];
            inp.current_velocity[d] = 0.1 * dir[d];
            inp.current_acceleration[d] = -0.5 * dir[d];
            inp.target_velocity[d] = 0.15 * dir[d];
            inp.target_acceleration[d] = 0.0;
            inp.max_velocity[d] = 2.0;
            inp.max_acceleration[d] = 5.0;
            inp.max_jerk[d] = 20.0;
        }
        CHECK( rk.calculate(inp, traj) == Result::Working );
        const auto profs = traj.get_profiles()[0];
        for (size_t d = 1; d < 6; ++d) {
            CHECK( array_eq(profs[d].t, profs[0].t) );
        }

        // Genuine non-collinear perturbation (1e-6) must NOT activate Phase
        inp.target_position[1] += 1e-6;
        CHECK( rk.calculate(inp, traj) == Result::Working );
        CHECK_FALSE( array_eq(traj.get_profiles()[0][1].t, traj.get_profiles()[0][0].t) );
    }

    SUBCASE("P2-2-maximal-duration-error-code-ordering") {
        // Case A: None + Discrete > 7600s returns ErrorTrajectoryDuration (-101), not -111
        {
            Ruckig<3> rk {0.01};
            InputParameter<3> inp;
            Trajectory<3> traj;
            inp.synchronization = Synchronization::None;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.current_position = {0.0, 0.0, 0.0};
            inp.current_velocity = {5.0, -2.5, 5.0};
            inp.current_acceleration = {15.0, -7.5, 15.0};
            inp.target_position = {1.0, 0.7, 0.4};
            inp.max_velocity = {2.0, 2.0, 2.0};
            inp.max_acceleration = {5.0, 5.0, 5.0};
            inp.max_jerk = {0.1, 0.1, 0.1};
            CHECK( rk.calculate(inp, traj) == Result::ErrorTrajectoryDuration );
        }

        // Case B: brake.duration > 7600s returns ErrorTrajectoryDuration (-101), not -110
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {1.774979328277533};
            inp.current_velocity = {1.772199821986121};
            inp.current_acceleration = {132.8567286871278};
            inp.target_position = {4.590717455736463};
            inp.target_velocity = {0.7208198041305341};
            inp.max_velocity = {4.637747889610824};
            inp.min_velocity = std::array<double, 1>{-4.859913966294995};
            inp.max_acceleration = {39.8503842937116};
            inp.min_acceleration = std::array<double, 1>{-1.158140182308316};
            inp.max_jerk = {0.6408245340969125};
            CHECK( rk.calculate(inp, traj) == Result::ErrorTrajectoryDuration );
        }
    }

    SUBCASE("P2-3-input-validation-hardening") {
        // Disabled DoF is skipped during validation
        {
            InputParameter<2> inp;
            inp.enabled = {false, true};
            inp.current_position = {nan, 0.0};
            inp.target_position = {0.0, 1.0};
            inp.max_velocity = {-1.0, 1.0};
            inp.max_acceleration = {1.0, 1.0};
            inp.max_jerk = {1.0, 1.0};
            CHECK( inp.validate<false>() );
        }

        // Infinite state, invalid minimum_duration, asymmetric -inf limits, Velocity inf aMax, NaN delta_time
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {inf};
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {1.0};
            inp.max_jerk = {1.0};
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );

            inp.current_position = {0.0};
            inp.current_velocity = {inf};
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );

            inp.current_velocity = {0.0};
            inp.minimum_duration = nan;
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );
            inp.minimum_duration = -5.0;
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );
            inp.minimum_duration = inf;
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );
            inp.minimum_duration = std::nullopt;

            inp.min_acceleration = std::array<double, 1>{-inf};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );
            inp.min_acceleration = std::nullopt;

            // Default max_acceleration=inf with Velocity interface rejected
            InputParameter<1> vel_inp;
            vel_inp.control_interface = ControlInterface::Velocity;
            vel_inp.target_velocity = {1.0};
            CHECK( rk.calculate(vel_inp, traj) == Result::ErrorInvalidInput );

            // Discrete with NaN delta_time rejected
            Ruckig<1> rk_nan {nan};
            InputParameter<1> disc_inp;
            disc_inp.duration_discretization = DurationDiscretization::Discrete;
            disc_inp.target_position = {1.0};
            disc_inp.max_velocity = {1.0};
            disc_inp.max_acceleration = {1.0};
            disc_inp.max_jerk = {1.0};
            CHECK( rk_nan.calculate(disc_inp, traj) == Result::ErrorInvalidInput );
        }
    }

    SUBCASE("P2-4-update-state-machine-and-initialization") {
        // Default InputParameter zero-initializes current_position, target_position, max_velocity
        {
            InputParameter<6> inp;
            for (size_t d = 0; d < 6; ++d) {
                CHECK( inp.current_position[d] == 0.0 );
                CHECK( inp.target_position[d] == 0.0 );
                CHECK( inp.max_velocity[d] == 0.0 );
            }
        }

        // Default Ruckig<6>() (delta_time = -1.0) rejects update() instead of negative extrapolation
        {
            Ruckig<6> rk;
            InputParameter<6> inp;
            OutputParameter<6> out;
            inp.target_position = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
            inp.max_velocity = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
            inp.max_acceleration = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
            inp.max_jerk = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
            CHECK( rk.update(inp, out) == Result::ErrorInvalidInput );
        }

        // did_section_change resets consistently across consecutive short trajectories after reset()
        {
            Ruckig<6> rk {0.01};
            InputParameter<6> inp;
            OutputParameter<6> out;
            inp.target_position = {0.001, 0.0, 0.0, 0.0, 0.0, 0.0};
            inp.max_velocity = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
            inp.max_acceleration = {100.0, 100.0, 100.0, 100.0, 100.0, 100.0};
            inp.max_jerk = {100000.0, 100000.0, 100000.0, 100000.0, 100000.0, 100000.0};
            CHECK( rk.update(inp, out) == Result::Finished );
            const bool dsc1 = out.did_section_change;
            CHECK( dsc1 );

            out.pass_to_input(inp);
            inp.target_position = {0.002, 0.0, 0.0, 0.0, 0.0, 0.0};
            rk.reset();
            CHECK( rk.update(inp, out) == Result::Finished );
            CHECK( out.did_section_change == dsc1 );
        }

        // Velocity interface ignores current_position/target_position/max_velocity/min_velocity (even if NaN)
        {
            Ruckig<6> rk {0.01};
            InputParameter<6> inp;
            OutputParameter<6> out;
            inp.control_interface = ControlInterface::Velocity;
            for (size_t d = 0; d < 6; ++d) {
                inp.current_position[d] = nan;
                inp.target_position[d] = nan;
                inp.max_velocity[d] = nan;
                inp.current_velocity[d] = 0.0;
                inp.target_velocity[d] = 1.0;
                inp.max_acceleration[d] = 2.0;
                inp.max_jerk[d] = 5.0;
            }
            CHECK( rk.validate_input<false>(inp) );
            int recalcs = 0;
            for (int k = 0; k < 5; ++k) {
                CHECK( rk.update(inp, out) == Result::Working );
                if (out.new_calculation) {
                    ++recalcs;
                }
                out.pass_to_input(inp);
            }
            CHECK( recalcs == 1 );
        }
    }
}

TEST_CASE("regression-r2-must-fix-and-should-fix") {
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    SUBCASE("MF-1-quartic-microscale-and-blocking-interval") {
        // Microscale 4 distinct roots: (x-1e-4)(x-1.5e-4)(x-2e-4)(x-2.5e-4)
        {
            const std::array<double, 4> rs {1e-4, 1.5e-4, 2e-4, 2.5e-4};
            const double a = -(rs[0] + rs[1] + rs[2] + rs[3]);
            const double b = rs[0]*rs[1] + rs[0]*rs[2] + rs[0]*rs[3] + rs[1]*rs[2] + rs[1]*rs[3] + rs[2]*rs[3];
            const double c = -(rs[0]*rs[1]*rs[2] + rs[0]*rs[1]*rs[3] + rs[0]*rs[2]*rs[3] + rs[1]*rs[2]*rs[3]);
            const double d = rs[0]*rs[1]*rs[2]*rs[3];
            auto sols = roots::solve_quart_monic(a, b, c, d);
            for (const double r : rs) {
                bool found {false};
                for (const double x : sols) {
                    if (std::abs(x - r) < 1e-10) found = true;
                }
                CHECK( found );
            }
        }
        // Mixed-scale roots {1e-7, 2e-7, 1.0, 2.0}
        {
            const std::array<double, 4> rs {1e-7, 2e-7, 1.0, 2.0};
            const double a = -(rs[0] + rs[1] + rs[2] + rs[3]);
            const double b = rs[0]*rs[1] + rs[0]*rs[2] + rs[0]*rs[3] + rs[1]*rs[2] + rs[1]*rs[3] + rs[2]*rs[3];
            const double c = -(rs[0]*rs[1]*rs[2] + rs[0]*rs[1]*rs[3] + rs[0]*rs[2]*rs[3] + rs[1]*rs[2]*rs[3]);
            const double d = rs[0]*rs[1]*rs[2]*rs[3];
            auto sols = roots::solve_quart_monic(a, b, c, d);
            size_t count {0};
            for ([[maybe_unused]] const double x : sols) ++count;
            CHECK( count == 4 );
            for (const double r : rs) {
                bool found {false};
                const double tol = (r < 1e-3) ? 1e-8 : 1e-12;
                for (const double x : sols) {
                    if (std::abs(x - r) <= tol) found = true;
                }
                CHECK( found );
            }
        }
        // Purely complex conjugate roots with tiny imaginary part im=3e-7 must yield 0 real roots
        {
            const double re = 1.0, im = 3e-7;
            const double q_b = -2.0 * re;
            const double q_c = re * re + im * im;
            auto sols = roots::solve_quart_monic(2.0 * q_b, q_b * q_b + 2.0 * q_c, 2.0 * q_b * q_c, q_c * q_c);
            CHECK( sols.begin() == sols.end() );
        }
        // End-to-end high-jerk blocking interval (jMax=50000): must keep fastest profile & exact endpoint across blocking interval
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {-0.002750904272317167};
            inp.current_acceleration = {1.566108112387269};
            inp.target_position = {-7.454034640698786e-7};
            inp.target_velocity = {-0.0009822796451247875};
            inp.target_acceleration = {5.172456721163522};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {50000.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.000348187).epsilon(1e-3) );

            inp.minimum_duration = 0.00051437;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.000992864).epsilon(1e-3) );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( std::abs(p - inp.target_position[0]) < 1e-12 );
            CHECK( std::abs(v - inp.target_velocity[0]) < 1e-9 );
            CHECK( std::abs(a - inp.target_acceleration[0]) < 1e-6 );
        }
    }

    SUBCASE("MF-2-high-limit-micro-displacement-no-fake-zero") {
        struct Case { double pd, vMax, aMax, jMax; };
        const Case cases[] = {
            {5e-7, 1e6, 1e8, 1e10},
            {1e-9, 1e6, 1e8, 1e10},
            {9e-7, 1e7, 1e9, 1e11},
            {1e-14, 1e-14, 2e-14, 5e-14},
        };
        for (const auto& c : cases) {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {c.pd};
            inp.max_velocity = {c.vMax};
            inp.max_acceleration = {c.aMax};
            inp.max_jerk = {c.jMax};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() > 0.0 );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( std::abs(p - c.pd) / c.pd < 1e-9 );
        }
        // Unreachable micro-displacement with zero acceleration/jerk limits must fail honestly (never return dur=0)
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {1e-10};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {0.0};
            inp.max_jerk = {0.0};
            CHECK( rk.calculate(inp, traj) == Result::ErrorZeroLimits );
        }
    }

    SUBCASE("MF-3-fold-point-no-spurious-blocking-interval") {
        // 2nd-order Position fold point: (0,1)->(1,1), aMax=1 must NOT block t=1.0
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.current_position = {0.0, 0.0};
            inp.current_velocity = {1.0, 0.0};
            inp.target_position = {1.0, 1.0};
            inp.target_velocity = {1.0, 0.0};
            inp.max_velocity = {5.0, 1.0};
            inp.max_acceleration = {1.0, inf};
            inp.max_jerk = {inf, inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(1.0) );
        }
        // 3rd-order Velocity fold point: (0,0.5)->(0.25,0.5), jMax=1 must NOT block t=0.5
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.per_dof_control_interface = std::array<ControlInterface, 2>{ControlInterface::Velocity, ControlInterface::Position};
            inp.current_velocity = {0.0, 0.0};
            inp.current_acceleration = {0.5, 0.0};
            inp.target_position = {0.0, 0.5};
            inp.target_velocity = {0.25, 0.0};
            inp.target_acceleration = {0.5, 0.0};
            inp.max_velocity = {1.0, 1.0};
            inp.max_acceleration = {2.0, inf};
            inp.max_jerk = {1.0, inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.5) );
        }
    }

    SUBCASE("MF-4-update-discrete-finished-state-and-continuous-no-early-stop") {
        // Discrete dt=0.01 and dt=1/60: on first Finished tick, new_section==sections, did_section_change==true, jerk==0, exact endpoint
        for (const double dt : {0.01, 1.0 / 60.0}) {
            for (int k_steps : {60, 77, 103}) {
                Ruckig<1> rk {dt};
                InputParameter<1> inp;
                OutputParameter<1> out;
                inp.duration_discretization = DurationDiscretization::Discrete;
                inp.current_position = {0.0};
                inp.target_position = {0.5};
                inp.max_velocity = {5.0};
                inp.max_acceleration = {20.0};
                inp.max_jerk = {200.0};
                inp.minimum_duration = k_steps * dt;
                Result res = Result::Working;
                int ticks = 0;
                while (ticks < k_steps + 5) {
                    res = rk.update(inp, out);
                    ++ticks;
                    if (res != Result::Working) break;
                    out.pass_to_input(inp);
                }
                CHECK( res == Result::Finished );
                CHECK( ticks == k_steps );
                CHECK( out.new_section == out.trajectory.get_profiles().size() );
                CHECK( out.did_section_change );
                CHECK( out.new_jerk[0] == 0.0 );
                CHECK( out.new_position[0] == doctest::Approx(0.5) );
                CHECK( out.new_velocity[0] == doctest::Approx(0.0) );
                CHECK( out.new_acceleration[0] == doctest::Approx(0.0) );
            }
        }
        // Continuous mode must NOT finish early when output.time < duration by 2e-7s
        {
            Ruckig<1> rk {1000.0};
            InputParameter<1> inp;
            OutputParameter<1> out;
            inp.duration_discretization = DurationDiscretization::Continuous;
            inp.current_position = {0.0};
            inp.target_position = {10.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {100.0};
            inp.minimum_duration = 1000.0000002;
            CHECK( rk.update(inp, out) == Result::Working );
            out.pass_to_input(inp);
            CHECK( rk.update(inp, out) == Result::Finished );
            CHECK( out.new_position[0] == doctest::Approx(10.0) );
        }
    }

    SUBCASE("MF-5-operator-neq-disabled-and-velocity-nan-no-recalc-loop") {
        // Disabled axis with NaN + minimum_duration must finish in bounded ticks with recalcs == 1
        {
            Ruckig<2> rk {0.1};
            InputParameter<2> inp;
            OutputParameter<2> out;
            inp.enabled = {false, true};
            inp.current_position = {nan, 0.0};
            inp.current_velocity = {nan, 0.0};
            inp.current_acceleration = {nan, 0.0};
            inp.target_position = {nan, 1.0};
            inp.max_velocity = {nan, 2.0};
            inp.max_acceleration = {nan, 5.0};
            inp.max_jerk = {nan, 20.0};
            inp.minimum_duration = 1.0;

            int recalcs = 0, ticks = 0;
            Result res = Result::Working;
            while (ticks < 20) {
                res = rk.update(inp, out);
                ++ticks;
                if (out.new_calculation) ++recalcs;
                if (res != Result::Working) break;
                out.pass_to_input(inp);
            }
            CHECK( res == Result::Finished );
            CHECK( recalcs == 1 );
            CHECK( ticks <= 15 );
        }
        // Velocity axis with NaN ignored fields + minimum_duration must finish with recalcs == 1
        {
            Ruckig<1> rk {0.1};
            InputParameter<1> inp;
            OutputParameter<1> out;
            inp.control_interface = ControlInterface::Velocity;
            inp.current_position = {nan};
            inp.target_position = {nan};
            inp.max_velocity = {nan};
            inp.min_velocity = std::array<double, 1>{nan};
            inp.current_velocity = {0.0};
            inp.target_velocity = {1.0};
            inp.max_acceleration = {5.0};
            inp.max_jerk = {20.0};
            inp.minimum_duration = 1.0;

            int recalcs = 0, ticks = 0;
            Result res = Result::Working;
            while (ticks < 20) {
                res = rk.update(inp, out);
                ++ticks;
                if (out.new_calculation) ++recalcs;
                if (res != Result::Working) break;
                out.pass_to_input(inp);
            }
            CHECK( res == Result::Finished );
            CHECK( recalcs == 1 );
            CHECK( ticks <= 12 );
        }
    }

    SUBCASE("MF-6-block-dedup-count6-and-count8") {
        auto make_prof = [](double T, Profile::Direction dir) {
            Profile p;
            p.t = {T, 0, 0, 0, 0, 0, 0};
            p.t_sum = {T, T, T, T, T, T, T};
            p.direction = dir;
            return p;
        };
        // count==6 with opposite-direction seam duplicate preserving feasible window (2.0, 3.0)
        {
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.5, Profile::Direction::UP);
            vp[2] = make_prof(2.0, Profile::Direction::UP);
            vp[3] = make_prof(2.0 + 1e-12, Profile::Direction::DOWN);
            vp[4] = make_prof(3.0, Profile::Direction::DOWN);
            vp[5] = make_prof(4.0, Profile::Direction::DOWN);
            size_t cnt = 6;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 5 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(2.5) );
            REQUIRE( blk.a.has_value() );
            REQUIRE( blk.b.has_value() );
            CHECK( blk.a->right <= blk.b->left );
        }
        // count==5 with interleaved same-direction ordering pairs (1,3) and (2,4) without overlap
        {
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.5, Profile::Direction::UP);
            vp[2] = make_prof(3.0, Profile::Direction::DOWN);
            vp[3] = make_prof(2.0, Profile::Direction::UP);
            vp[4] = make_prof(4.0, Profile::Direction::DOWN);
            Block blk;
            CHECK( Block::calculate_block(blk, vp, 5) );
            CHECK_FALSE( blk.is_blocked(2.5) );
            REQUIRE( blk.a.has_value() );
            REQUIRE( blk.b.has_value() );
            CHECK( blk.a->right <= blk.b->left );
        }
        // count==8 with 3 seam duplicate pairs collapses cleanly to 5 with non-overlapping intervals
        {
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(2.0, Profile::Direction::UP);
            vp[2] = make_prof(2.0 + 1e-12, Profile::Direction::UP);
            vp[3] = make_prof(3.0, Profile::Direction::UP);
            vp[4] = make_prof(3.0 + 1e-12, Profile::Direction::UP);
            vp[5] = make_prof(4.0, Profile::Direction::DOWN);
            vp[6] = make_prof(5.0, Profile::Direction::DOWN);
            vp[7] = make_prof(5.0 + 1e-12, Profile::Direction::DOWN);
            size_t cnt = 8;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 5 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK( blk.a.has_value() );
            CHECK( blk.b.has_value() );
            CHECK( blk.a->right <= blk.b->left );
        }
    }

    SUBCASE("MF-7-dynamic-dofs-tick2-resize-validation") {
        Ruckig<DynamicDOFs, MinimalRuntimeVector> rk {3, 0.01};
        InputParameter<DynamicDOFs, MinimalRuntimeVector> inp {3};
        OutputParameter<DynamicDOFs, MinimalRuntimeVector> out {3};
        inp.current_position = {0.0, 0.0, 0.0};
        inp.target_position = {1.0, 1.0, 1.0};
        inp.max_velocity = {2.0, 2.0, 2.0};
        inp.max_acceleration = {5.0, 5.0, 5.0};
        inp.max_jerk = {20.0, 20.0, 20.0};

        CHECK( rk.update(inp, out) == Result::Working );
        out.pass_to_input(inp);

        // Shrink on tick 2 (previously bypassed validation/UB in operator!=)
        inp.target_position.resize(2);
        CHECK( rk.update(inp, out) == Result::ErrorInvalidInput );

        // Grow on tick 2
        inp.target_position.resize(5);
        CHECK( rk.update(inp, out) == Result::ErrorInvalidInput );
    }

    SUBCASE("MF-8-dynamic-dofs-aux-api-bounds-check") {
        RuckigThrow<DynamicDOFs> rk {3, 0.01};
        InputParameter<DynamicDOFs> inp {3};
        Trajectory<DynamicDOFs> traj {3};
        inp.current_position = {0.0, 0.0, 0.0};
        inp.target_position = {1.0, 2.0, 3.0};
        inp.max_velocity = {2.0, 2.0, 2.0};
        inp.max_acceleration = {5.0, 5.0, 5.0};
        inp.max_jerk = {20.0, 20.0, 20.0};
        CHECK( rk.calculate(inp, traj) == Result::Working );

        // Short extrema vector throws instead of heap OOB
        std::vector<Bound> short_ext(2);
        CHECK_THROWS_AS( traj.get_position_extrema(short_ext), RuckigError );

        // Mismatched inner DoF count and outer time count in at_times throw (unified std::vector API)
        std::vector<double> times {0.0, 0.5};
        std::vector<std::vector<double>> bad_outer(1, std::vector<double>(3, 0.0));
        std::vector<std::vector<double>> ok_mat(2, std::vector<double>(3, 0.0));
        std::vector<std::vector<double>> bad_inner(2, std::vector<double>(2, 0.0));
        CHECK_THROWS_AS( traj.at_times(times, bad_outer, ok_mat, ok_mat), RuckigError );
        CHECK_THROWS_AS( traj.at_times(times, ok_mat, bad_inner, ok_mat), RuckigError );
        CHECK_THROWS_AS( traj.at_times(times, bad_inner, ok_mat, ok_mat), RuckigError );

        // Short threshold or intermediate waypoint in filter_intermediate_positions throws
        inp.intermediate_positions = {{0.5, 1.0, 1.5}};
        CHECK_THROWS_AS( rk.filter_intermediate_positions(inp, {0.01, 0.01}), RuckigError );
        inp.intermediate_positions = {{0.5, 1.0}};
        CHECK_THROWS_AS( rk.filter_intermediate_positions(inp, {0.01, 0.01, 0.01}), RuckigError );
    }

    SUBCASE("MF-9-first-state-at-position-offset-shortseg-nan") {
        // Large coordinate offset: out-of-range query must return nullopt (no false positive)
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {1e6};
            inp.target_position = {1e6 + 0.001};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {100.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK_FALSE( traj.get_first_time_at_position(0, 1e6 + 0.001 + 1e-4).has_value() );
            CHECK_FALSE( traj.get_first_time_at_position(0, 1e6 - 1e-4).has_value() );
            CHECK_FALSE( traj.get_first_time_at_position(0, nan).has_value() );
            CHECK_FALSE( traj.get_first_time_at_position(0, 1e6 + 0.0005, nan).has_value() );
            CHECK_FALSE( traj.get_first_time_at_position(0, 1e6 + 0.0005, inf).has_value() );
        }
        // Short high-jerk segment self-query across interior and endpoint samples
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {1e-5};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {1000.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const double dur = traj.get_duration();
            for (int k = 1; k <= 10; ++k) {
                const double t_q = dur * (static_cast<double>(k) / 10.0);
                double pq {0.0}, vq {0.0}, aq {0.0};
                traj.at_time(t_q, pq, vq, aq);
                const auto found = traj.get_first_time_at_position(0, pq);
                REQUIRE( found.has_value() );
                double pf {0.0}, vf {0.0}, af {0.0};
                traj.at_time(*found, pf, vf, af);
                CHECK( std::abs(pf - pq) < 1e-11 );
            }
        }
    }

    SUBCASE("MF-10-brake-high-jerk-asymmetric-and-second-order-zero-vel") {
        // High jerk + tiny limit span brake must remain finite, non-negative, and not escape in wrong direction
        {
            BrakeProfile b;
            b.get_position_brake_trajectory(10.0, 0.0, 1.0, -1.0, 0.01, -0.01, 1e12);
            CHECK( std::isfinite(b.duration) );
            CHECK( b.t[0] >= 0.0 );
            CHECK( b.t[1] >= 0.0 );
            double p = 0.0, v = 10.0, a = 0.0;
            b.finalize(p, v, a);
            CHECK( std::isfinite(v) );
            CHECK( v <= 1.0 + 1e-6 );
            CHECK( v >= -1.0 - 1e-6 );
        }
        // Strongly asymmetric tiny aMin=-1e-14 brake
        {
            BrakeProfile b;
            b.get_velocity_brake_trajectory(-5.0, 1.0, -1e-14, 1e12);
            CHECK( std::isfinite(b.duration) );
            CHECK( b.t[0] >= 0.0 );
            CHECK( b.t[1] >= 0.0 );
            double p = 0.0, v = 0.0, a = -5.0;
            b.finalize(p, v, a);
            CHECK( a >= -1e-14 - 1e-9 );
            CHECK( a <= 1.0 + 1e-9 );
        }
        // 2nd-order Position with vMax==vMin==0 braking smoothly to target without -104
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {1.0};
            inp.target_position = {0.05};
            inp.target_velocity = {0.0};
            inp.max_velocity = {0.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.1) );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(0.05) );
            CHECK( v == doctest::Approx(0.0) );
        }
    }

    SUBCASE("MF-11-high-acc-jerk-blocking-interval-24-points") {
        InputParameter<1> inp;
        inp.current_position = {0.0};
        inp.target_position = {0.0881269525315579};
        inp.current_velocity = {300.367173493077};
        inp.target_velocity = {218.922679498627};
        inp.current_acceleration = {714630.324494451};
        inp.target_acceleration = {-2158521.41518098};
        inp.max_velocity = {332.767641615413};
        inp.max_acceleration = {12984542.7246693};
        inp.max_jerk = {22255008015.5659};

        Ruckig<1> rk {0.001};
        Trajectory<1> traj;
        for (int k = 2; k <= 25; ++k) {
            const double md = 0.000278369228716827 * (1.0 + 0.05 * k);
            inp.minimum_duration = md;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() >= md - 1e-12 );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( std::abs(p - inp.target_position[0]) < 1e-6 );
            CHECK( std::abs(v - inp.target_velocity[0]) < 1e-4 );
            CHECK( std::abs(a - inp.target_acceleration[0]) < 1.0 );
        }
    }

    SUBCASE("SF-3-profile-check-initial-overshoot-envelope") {
        // Exact endpoint integration helper for UDDU with (t0, t2) non-zero
        auto eval_uddu_t0_t2 = [](double v0, double a0, double jf, double t0, double t2) {
            double p = 0.0, v = v0, a = a0;
            p += t0 * (v + t0 * (a / 2.0 + t0 * jf / 6.0));
            v += t0 * (a + t0 * jf / 2.0);
            a += t0 * jf;
            p += t2 * (v + t2 * (a / 2.0 + t2 * (-jf) / 6.0));
            v += t2 * (a + t2 * (-jf) / 2.0);
            a += t2 * (-jf);
            return std::make_tuple(p, v, a);
        };

        // 1) Non-physical overshoot: v0=0.9, a0=1.5, jMax=10 -> natural peak 1.0125;
        //    weak jf=-2.0 overshoots to v_a_zero = 1.4625 in segment 0 while v[1..7] stay within [-1,1] -> must be rejected!
        {
            const auto [pf, vf, af] = eval_uddu_t0_t2(0.9, 1.5, -2.0, 1.5, 0.75);
            Profile p;
            p.set_boundary(0.0, 0.9, 1.5, pf, vf, af);
            p.t = {1.5, 0.0, 0.75, 0.0, 0.0, 0.0, 0.0};
            CHECK_FALSE( p.check_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(2.25, -2.0, 1.0, -1.0, 2.0, -2.0, 10.0) );
        }
        // 2) Legitimate physical natural overshoot: jf=-10.0 reaches exactly v_init_max = 1.0125 -> must be accepted!
        {
            const auto [pf, vf, af] = eval_uddu_t0_t2(0.9, 1.5, -10.0, 0.3, 0.15);
            Profile p;
            p.set_boundary(0.0, 0.9, 1.5, pf, vf, af);
            p.t = {0.3, 0.0, 0.15, 0.0, 0.0, 0.0, 0.0};
            CHECK( p.check_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.45, -10.0, 1.0, -1.0, 2.0, -2.0, 10.0) );
        }
    }

    SUBCASE("SF-4-5-6-7-solver-edge-cases") {
        // SF-4: High jerk a0 > aMax must NOT be masked as an acceleration jump by Step1 clamping
        {
            Profile p;
            p.set_boundary(0.0, 0.0, 10.003, 1.0, 0.0, 0.0);
            PositionThirdOrderStep1 s1 {0.0, 0.0, 10.003, 1.0, 0.0, 0.0, 1.0, -1.0, 10.0, -10.0, 1e12};
            Block blk;
            CHECK_FALSE( s1.get_profile(p, blk) );

            // Full Ruckig<1> brakes a0=10.003 down to aMax=10.0 cleanly and succeeds
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_acceleration = {10.003};
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {1e12};
            CHECK( rk.calculate(inp, traj) == Result::Working );
        }
        // SF-5: time_all_vel target-side af boundary fallback
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            const double jMax = 10.0;
            const double af = -2e-7;
            inp.current_position = {0.0};
            inp.target_position = {10.0};
            inp.target_velocity = {1.0 - (af * af) / (2.0 * jMax)};
            inp.target_acceleration = {af};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {jMax};
            CHECK( rk.validate_input<false>(inp, false, true) );
            CHECK( rk.calculate(inp, traj) == Result::Working );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(10.0) );
            CHECK( v == doctest::Approx(inp.target_velocity[0]) );
            CHECK( std::abs(a - af) < 1e-9 );
        }
        // SF-6: 2nd-order Position asymmetric zero acceleration & asymmetric zero velocity
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.target_position = {1.0};
            inp.target_velocity = {2.0};
            inp.max_velocity = {5.0};
            inp.max_acceleration = {2.0};
            inp.min_acceleration = std::array<double, 1>{0.0};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(1.0) );
            inp.minimum_duration = 5.0;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(5.0) );

            // Asymmetric zero velocity: vMax=1, vMin=0 feasible window & 2-DoF sync
            Ruckig<2> rk2 {0.01};
            InputParameter<2> inp2;
            Trajectory<2> traj2;
            inp2.current_position = {0.0, 0.0};
            inp2.current_velocity = {1.0, 0.0};
            inp2.target_position = {0.5, 0.55};
            inp2.target_velocity = {1.0, 0.0};
            inp2.max_velocity = {1.0, 1.0};
            inp2.min_velocity = std::array<double, 2>{0.0, -1.0};
            inp2.max_acceleration = {10.0, inf};
            inp2.max_jerk = {inf, inf};
            CHECK( rk2.calculate(inp2, traj2) == Result::Working );
            CHECK( traj2.get_duration() == doctest::Approx(0.55) );
        }
        // SF-7: Step2 micro-time (tf=1e-6) and long-duration (tf=5000) convergence
        {
            Ruckig<1> rk {0.001};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {1e-9};
            inp.max_velocity = {1e6};
            inp.max_acceleration = {1e8};
            inp.max_jerk = {1e10};
            inp.minimum_duration = 5e-6;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(5e-6) );
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( std::abs(p - 1e-9) < 1e-15 );

            InputParameter<1> inp_long;
            inp_long.current_position = {0.0};
            inp_long.target_position = {10.0};
            inp_long.max_velocity = {2.0};
            inp_long.max_acceleration = {5.0};
            inp_long.max_jerk = {20.0};
            inp_long.minimum_duration = 5000.0;
            CHECK( rk.calculate(inp_long, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(5000.0) );
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p == doctest::Approx(10.0) );
        }
    }

    SUBCASE("SF-8-9-collinear-order-discretize-and-validation") {
        // SF-8: 2nd-order Position & Velocity Phase sync ignores stale non-collinear current/target acceleration
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::Phase;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {2.0, 1.0};
            inp.current_acceleration = {1.23, 0.0};
            inp.target_acceleration = {-0.77, 0.44};
            inp.max_velocity = {2.0, 2.0};
            inp.max_acceleration = {4.0, 4.0};
            inp.max_jerk = {inf, inf};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );

            inp.control_interface = ControlInterface::Velocity;
            inp.current_velocity = {0.0, 0.0};
            inp.target_velocity = {2.0, 1.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( array_eq(traj.get_profiles()[0][0].t, traj.get_profiles()[0][1].t) );
        }
        // SF-9a: discretize_duration edge cases (0 < t <= tol -> dt; 0.3 - 6*ulp -> 3*0.1; dt=1e-12 @ dur~1000)
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.max_velocity = {1.0};
            inp.max_acceleration = {1.0};
            inp.max_jerk = {1.0};
            inp.minimum_duration = 5e-16;
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.01) );
        }
        {
            Ruckig<1> rk {0.1};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.current_velocity = {1.0};
            inp.target_velocity = {1.0};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {0.0};
            inp.max_jerk = {0.0};
            double tp = 0.3;
            for (int k = 0; k < 6; ++k) tp = std::nextafter(tp, 0.0);
            inp.target_position = {tp};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == 3.0 * 0.1 );
        }
        {
            Ruckig<1> rk {1e-12};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.target_position = {1000.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {10.0};
            inp.max_jerk = {100.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            const double dur = traj.get_duration();
            const double k = std::round(dur / 1e-12);
            CHECK( std::abs(dur - k * 1e-12) <= 2e-13 );
        }
        // SF-9b: 1st-order Position rejects infinite max_velocity / min_velocity
        {
            Ruckig<1> rk {0.01};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.target_position = {1.0};
            inp.max_velocity = {inf};
            inp.max_acceleration = {inf};
            inp.max_jerk = {inf};
            CHECK( rk.calculate(inp, traj) == Result::ErrorInvalidInput );
        }
        // SF-9c: Bound zero-initialization for disabled / Velocity NaN position avoids uninitialized t_min/t_max
        {
            Ruckig<2> rk {0.01};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.enabled = {false, true};
            inp.current_position = {nan, 0.0};
            inp.target_position = {nan, 1.0};
            inp.max_velocity = {nan, 2.0};
            inp.max_acceleration = {nan, 5.0};
            inp.max_jerk = {nan, 20.0};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<Bound, 2> ext;
            traj.get_position_extrema(ext);
            CHECK( std::isfinite(ext[0].t_min) );
            CHECK( std::isfinite(ext[0].t_max) );
            CHECK( ext[1].max == doctest::Approx(1.0) );
        }
    }

    SUBCASE("MF-12-stationary-sub-epsilon-residual-multi-dof-sync") {
        // Real 7-DoF online teleop regression: a joint saturated at its limit (p0 == pf) carries
        // sub-epsilon velocity/acceleration roundoff dust from at_time() while other axes move.
        {
            Ruckig<7> rk {0.005};
            InputParameter<7> inp;
            Trajectory<7> traj;
            inp.max_velocity = {3.14, 3.14, 3.14, 3.14, 3.14, 3.14, 3.14};
            inp.max_acceleration = {60.0, 60.0, 60.0, 90.0, 90.0, 90.0, 90.0};
            inp.max_jerk = {1800.0, 1800.0, 1800.0, 2400.0, 2400.0, 2400.0, 2400.0};
            inp.current_position = {-1.664282660803034, -1.042663260721634, 2.310438395860796, -1.924085455995881, -1.351369522455443, 0.9972, 0.7143984511433517};
            inp.current_velocity = {0.05843436255541043, 0.1289245928044587, -0.02125578876424192, 0.135913790608782, 0.4270469454063974, -2.034624031681631e-23, -0.03401581986032502};
            inp.current_acceleration = {0.0, 0.0, 0.0, 0.0, 22.24506035317871, 0.0, 0.0};
            inp.target_position = {-1.62369791352065, -1.0427016943728, 2.30153919821033, -1.91123014272579, -1.37668519004817, 0.9972, 0.74823194064721};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<double, 7> p, v, a;
            traj.at_time(traj.get_duration(), p, v, a);
            for (size_t d = 0; d < 7; ++d) {
                CHECK( std::abs(p[d] - inp.target_position[d]) < 1e-8 );
                CHECK( std::abs(v[d]) < 1e-7 );
                CHECK( std::abs(a[d]) < 1e-6 );
            }
        }
        // Stationary axis with sub-epsilon v0/a0 at both normal and large coordinate offset (|p0| > 16)
        const double offsets[] = {0.9972, 100.0};
        const double v_dusts[] = {-2.03e-23, 1e-16, 1e-12, 0.0};
        const double a_dusts[] = {0.0, 1.77e-15};
        for (const double p_off : offsets) {
            for (const double vd : v_dusts) {
                for (const double ad : a_dusts) {
                    Ruckig<2> rk {0.005};
                    InputParameter<2> inp;
                    Trajectory<2> traj;
                    inp.max_velocity = {3.14, 3.14};
                    inp.max_acceleration = {90.0, 90.0};
                    inp.max_jerk = {2400.0, 2400.0};
                    inp.current_position = {0.0, p_off};
                    inp.target_position = {1.0, p_off};
                    inp.current_velocity = {0.0, vd};
                    inp.current_acceleration = {0.0, ad};
                    CHECK( rk.calculate(inp, traj) == Result::Working );
                    std::array<double, 2> p, v, a;
                    traj.at_time(traj.get_duration(), p, v, a);
                    CHECK( std::abs(p[0] - 1.0) < 1e-8 );
                    CHECK( std::abs(p[1] - p_off) < 1e-8 );
                }
            }
        }
        // Velocity control with sub-epsilon a0 dust on stationary axis
        {
            Ruckig<2> rk {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.max_acceleration = {60.0, 60.0};
            inp.max_jerk = {1800.0, 1800.0};
            inp.current_velocity = {0.0, 1.5};
            inp.target_velocity = {3.0, 1.5};
            inp.current_acceleration = {0.0, 1.77e-15};
            CHECK( rk.calculate(inp, traj) == Result::Working );
            std::array<double, 2> p, v, a;
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( std::abs(v[0] - 3.0) < 1e-8 );
            CHECK( std::abs(v[1] - 1.5) < 1e-8 );
        }
    }
}

TEST_CASE("regression-r2-industrial-audit") {
    const double inf = std::numeric_limits<double>::infinity();

    SUBCASE("R2-1-update-and-calculate-failed-transaction-preservation") {
        // 14-DoF online loop: failed update() (-101, -104) must preserve active output.trajectory
        // so falling back to the previous valid input continues bit-identically.
        {
            Ruckig<14> otg {0.005}, otg_ref {0.005};
            InputParameter<14> inp, inp_ref;
            OutputParameter<14> out, out_ref;
            inp.max_velocity.fill(3.14);
            inp.max_acceleration = {7.8, 7.8, 15.5, 15.5, 15.7, 15.7, 15.7, 7.8, 7.8, 15.5, 15.5, 15.7, 15.7, 15.7};
            inp.max_jerk = {1500.0, 1500.0, 1550.0, 1750.0, 1750.0, 1750.0, 1750.0, 1500.0, 1500.0, 1550.0, 1750.0, 1750.0, 1750.0, 1750.0};
            inp.current_position = {1.1, -1.52, -1.52, -1.1, 0.0, 0.2, -0.1, -1.1, -1.52, 1.52, -1.1, 0.1, -0.2, 0.3};
            inp.target_position = {0.7, -1.1, -1.2, -0.5, 0.4, -0.3, 0.5, -0.7, -1.0, 1.1, -0.6, -0.3, 0.4, -0.2};
            inp_ref = inp;

            CHECK( otg.update(inp, out) == Result::Working );
            const double dur1 = out.trajectory.get_duration();
            out.pass_to_input(inp);

            CHECK( otg_ref.update(inp_ref, out_ref) == Result::Working );
            out_ref.pass_to_input(inp_ref);
            CHECK( otg_ref.update(inp_ref, out_ref) == Result::Working );

            // Transient -101 (ErrorTrajectoryDuration)
            InputParameter<14> inp_101 = inp;
            inp_101.target_position[13] = 50000.0;
            CHECK( otg.update(inp_101, out) == Result::ErrorTrajectoryDuration );
            CHECK( out.trajectory.get_duration() == dur1 );

            // Transient -104 (ErrorZeroLimits) after mutating dof 0..4 with new target
            InputParameter<14> inp_104 = inp;
            inp_104.target_position[0] = -2.0;
            inp_104.max_jerk[5] = 0.0;
            CHECK( otg.update(inp_104, out) == Result::ErrorZeroLimits );
            CHECK( out.trajectory.get_duration() == dur1 );

            // Fallback to previous valid input must match uninterrupted reference bit-identically
            CHECK( otg.update(inp, out) == Result::Working );
            CHECK_FALSE( out.new_calculation );
            for (size_t d = 0; d < 14; ++d) {
                CHECK( out.new_position[d] == out_ref.new_position[d] );
                CHECK( out.new_velocity[d] == out_ref.new_velocity[d] );
                CHECK( out.new_acceleration[d] == out_ref.new_acceleration[d] );
                CHECK( out.new_jerk[d] == out_ref.new_jerk[d] );
            }
        }
        // 2-DoF -104 with brake triggered on dof 0 + RuckigThrow exception safety + DynamicDOFs + direct calculate()
        {
            RuckigThrow<2> otg {0.005};
            Ruckig<2> otg_ref {0.005};
            InputParameter<2> inp, inp_ref;
            OutputParameter<2> out, out_ref;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {7.8, 7.8};
            inp.max_jerk = {150.0, 150.0};
            inp.target_position = {1.0, 0.5};
            inp_ref = inp;

            CHECK( otg.update(inp, out) == Result::Working );
            out.pass_to_input(inp);
            CHECK( otg_ref.update(inp_ref, out_ref) == Result::Working );
            out_ref.pass_to_input(inp_ref);
            CHECK( otg_ref.update(inp_ref, out_ref) == Result::Working );

            InputParameter<2> inp_bad = inp;
            inp_bad.max_velocity[0] = 0.05;
            inp_bad.max_jerk[1] = 0.0;
            CHECK_THROWS_AS( otg.update(inp_bad, out), RuckigError );

            CHECK( otg.update(inp, out) == Result::Working );
            CHECK_FALSE( out.new_calculation );
            CHECK( out.new_position[0] == out_ref.new_position[0] );
            CHECK( out.new_velocity[0] == out_ref.new_velocity[0] );
            CHECK( out.new_acceleration[0] == out_ref.new_acceleration[0] );

            // P0-2: when axis 0 already exceeds 7.6e3 s, ErrorTrajectoryDuration (-101) takes priority over -104
            // and RuckigThrow must return -101 without throwing or corrupting the active trajectory.
            out.pass_to_input(inp);
            out_ref.pass_to_input(inp_ref);
            InputParameter<2> inp_dur_first = inp;
            inp_dur_first.max_velocity[0] = 0.0001;
            inp_dur_first.max_jerk[1] = 0.0;
            CHECK( otg.update(inp_dur_first, out) == Result::ErrorTrajectoryDuration );
            CHECK( otg_ref.update(inp_ref, out_ref) == Result::Working );
            CHECK( otg.update(inp, out) == Result::Working );
            CHECK_FALSE( out.new_calculation );
            CHECK( out.new_position[0] == out_ref.new_position[0] );
            CHECK( out.new_velocity[0] == out_ref.new_velocity[0] );
            CHECK( out.new_acceleration[0] == out_ref.new_acceleration[0] );
        }
        {
            Ruckig<DynamicDOFs> otg {3, 0.005};
            InputParameter<DynamicDOFs> inp {3};
            Trajectory<DynamicDOFs> traj {3};
            inp.max_velocity = {3.0, 3.0, 3.0};
            inp.max_acceleration = {10.0, 10.0, 10.0};
            inp.max_jerk = {100.0, 100.0, 100.0};
            inp.target_position = {1.0, 0.5, -0.5};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const double valid_dur = traj.get_duration();
            std::vector<double> p_before(3), p_after(3);
            traj.at_time(0.5 * valid_dur, p_before);

            InputParameter<DynamicDOFs> inp_bad = inp;
            inp_bad.target_position[0] = 0.2;
            inp_bad.max_jerk[2] = 0.0;
            CHECK( otg.calculate(inp_bad, traj) == Result::ErrorZeroLimits );
            CHECK( traj.get_duration() == valid_dur );
            traj.at_time(0.5 * valid_dur, p_after);
            CHECK( p_after == p_before );
        }
    }

    SUBCASE("R2-2-block-dedup-count5-seam-duplicates") {
        // Marvin M6 J1/J2 real limits: pd == 0.0 must preserve feasible window [0.001766, 0.002450]
        for (const double pd : {0.0, 1e-10}) {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {7.8, 7.8};
            inp.max_jerk = {1500.0, 1500.0};
            inp.current_velocity = {-0.005, 0.0};
            inp.current_acceleration = {5.0, 0.0};
            inp.target_position = {pd, 0.0};
            inp.target_velocity = {0.005, 0.0};
            inp.target_acceleration = {5.0, 0.0};
            inp.minimum_duration = 0.0020;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(0.0020) );
        }
        // Macroscopic time scale (Continuous and Discrete): no 5.44x duration jump at pd == 0.0
        for (const auto disc : {DurationDiscretization::Continuous, DurationDiscretization::Discrete}) {
            for (const double pd : {0.0, 1e-8}) {
                Ruckig<2> otg {0.005};
                InputParameter<2> inp;
                Trajectory<2> traj;
                inp.duration_discretization = disc;
                inp.max_velocity = {3.14, 3.14};
                inp.max_acceleration = {7.8, 7.8};
                inp.max_jerk = {15.0, 15.0};
                inp.current_velocity = {-0.5, 0.0};
                inp.current_acceleration = {5.0, 0.0};
                inp.target_position = {pd, 0.0};
                inp.target_velocity = {0.5, 0.0};
                inp.target_acceleration = {5.0, 0.0};
                inp.minimum_duration = 0.20;
                CHECK( otg.calculate(inp, traj) == Result::Working );
                CHECK( traj.get_duration() == doctest::Approx(0.20) );
            }
        }
        // Duplicate same-interval seam at pd == 0.0 must collapse to single interval (blk.b == nullopt)
        {
            Profile pin;
            pin.set_boundary(0.0, -0.8, 6.5, 0.0, 0.8, 6.5);
            pin.brake.duration = 0.0;
            pin.accel.duration = 0.0;
            PositionThirdOrderStep1 s1 {0.0, -0.8, 6.5, 0.0, 0.8, 6.5, 3.14, -3.14, 7.8, -7.8, 15.0};
            Block blk;
            CHECK( s1.get_profile(pin, blk) );
            CHECK( blk.a.has_value() );
            CHECK_FALSE( blk.b.has_value() );
            CHECK_FALSE( blk.is_blocked(0.25) );
        }
        // Direct unit tests of Block::deduplicate_even_profiles for count==5 and count==6
        auto make_prof = [](double T, Profile::Direction dir) {
            Profile p;
            p.t = {T, 0, 0, 0, 0, 0, 0};
            p.t_sum = {T, T, T, T, T, T, T};
            p.direction = dir;
            return p;
        };
        {
            // count==5 with 2 mixed-dir seam duplicate pairs collapses cleanly to 3
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[2] = make_prof(2.0, Profile::Direction::UP);
            vp[3] = make_prof(2.0 + 1e-13, Profile::Direction::DOWN);
            vp[4] = make_prof(3.0, Profile::Direction::UP);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(1.5) );
            CHECK( blk.is_blocked(2.5) );
            CHECK_FALSE( blk.b.has_value() );
        }
        {
            // count==6 with 3 mixed-dir seam duplicate pairs collapses cleanly to 3
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.0, Profile::Direction::DOWN);
            vp[2] = make_prof(2.0, Profile::Direction::UP);
            vp[3] = make_prof(2.0, Profile::Direction::DOWN);
            vp[4] = make_prof(3.0, Profile::Direction::UP);
            vp[5] = make_prof(3.0, Profile::Direction::DOWN);
            size_t cnt = 6;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(1.5) );
            CHECK( blk.is_blocked(2.5) );
            CHECK_FALSE( blk.b.has_value() );
        }
        {
            // count==5 with 1 touching boundary stays 5 (preserves both genuine blocked intervals)
            std::array<Profile, 10> vp;
            vp[0] = make_prof(0.5, Profile::Direction::UP);
            vp[1] = make_prof(0.5, Profile::Direction::DOWN);
            vp[2] = make_prof(1.2, Profile::Direction::DOWN);
            vp[3] = make_prof(1.5, Profile::Direction::UP);
            vp[4] = make_prof(2.0, Profile::Direction::UP);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 5 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK( blk.is_blocked(0.8) );
            CHECK_FALSE( blk.is_blocked(1.35) );
            CHECK( blk.is_blocked(1.75) );
        }
        {
            // count==5 with 2 same-direction tangency folds stays 5 (never creates bogus [1.0, 1.5])
            std::array<Profile, 10> vp;
            vp[0] = make_prof(0.5, Profile::Direction::UP);
            vp[1] = make_prof(1.0, Profile::Direction::DOWN);
            vp[2] = make_prof(1.0, Profile::Direction::DOWN);
            vp[3] = make_prof(1.5, Profile::Direction::UP);
            vp[4] = make_prof(1.5, Profile::Direction::UP);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 5 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(1.25) );
        }
        {
            // count==5 with odd non-min direction parity (3 UP + 1 DOWN) collapses to 3 without overlapping intervals
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.0, Profile::Direction::DOWN);
            vp[2] = make_prof(2.0, Profile::Direction::UP);
            vp[3] = make_prof(2.0, Profile::Direction::UP);
            vp[4] = make_prof(3.0, Profile::Direction::UP);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(1.5) );
            CHECK( blk.is_blocked(2.5) );
        }
        {
            // count==7 over 3 distinct boundary times {1, 2, 3} collapses all the way to 3 (preserves [2, 3])
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.0, Profile::Direction::DOWN);
            vp[2] = make_prof(2.0, Profile::Direction::UP);
            vp[3] = make_prof(2.0, Profile::Direction::UP);
            vp[4] = make_prof(2.0, Profile::Direction::DOWN);
            vp[5] = make_prof(3.0, Profile::Direction::UP);
            vp[6] = make_prof(3.0, Profile::Direction::UP);
            size_t cnt = 7;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(1.5) );
            CHECK( blk.is_blocked(2.5) );
        }
        {
            // count==5 with duplicated t_min and second duplicate collapses to 3 instead of blocking [1, 2]
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.0, Profile::Direction::UP);
            vp[2] = make_prof(2.0, Profile::Direction::UP);
            vp[3] = make_prof(2.0, Profile::Direction::UP);
            vp[4] = make_prof(3.0, Profile::Direction::UP);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block blk;
            CHECK( Block::calculate_block(blk, vp, cnt) );
            CHECK_FALSE( blk.is_blocked(1.5) );
            CHECK( blk.is_blocked(2.5) );
        }
        {
            // Direct calculate_block(5) rejects odd non-min direction parity instead of pairing cross-direction
            std::array<Profile, 10> vp;
            vp[0] = make_prof(1.0, Profile::Direction::UP);
            vp[1] = make_prof(1.5, Profile::Direction::UP);
            vp[2] = make_prof(1.5, Profile::Direction::DOWN);
            vp[3] = make_prof(2.0, Profile::Direction::UP);
            vp[4] = make_prof(3.0, Profile::Direction::UP);
            Block blk;
            CHECK_FALSE( Block::calculate_block(blk, vp, 5) );
        }
    }

    SUBCASE("R2-3-asymmetric-zero-limits-sign-symmetry") {
        // 3rd-order Velocity sync with aMax==0, aMin<0 vs exact mirror aMax>0, aMin==0
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj_neg, traj_pos;
            inp.control_interface = ControlInterface::Velocity;
            inp.max_acceleration = {0.0, 10.0};
            inp.min_acceleration = std::array<double, 2>{-10.0, -10.0};
            inp.max_jerk = {100.0, 100.0};
            inp.current_velocity = {5.0, 0.0};
            inp.current_acceleration = {-10.0, 0.0};
            inp.target_velocity = {4.0, 1.0};
            inp.target_acceleration = {-10.0, 0.0};
            inp.minimum_duration = 0.15;
            CHECK( otg.calculate(inp, traj_neg) == Result::Working );

            inp.max_acceleration = {10.0, 10.0};
            inp.min_acceleration = std::array<double, 2>{0.0, -10.0};
            inp.current_velocity = {-5.0, 0.0};
            inp.current_acceleration = {10.0, 0.0};
            inp.target_velocity = {-4.0, 1.0};
            inp.target_acceleration = {10.0, 0.0};
            CHECK( otg.calculate(inp, traj_pos) == Result::Working );
            CHECK( traj_neg.get_duration() == doctest::Approx(traj_pos.get_duration()) );
        }
        // 2nd-order Position sync with vMax==0, vMin<0 vs exact mirror vMax>0, vMin==0
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj_neg, traj_pos;
            inp.max_acceleration = {10.0, 10.0};
            inp.min_acceleration = std::array<double, 2>{-10.0, -10.0};
            inp.max_jerk = {inf, inf};
            inp.minimum_duration = 0.132476;

            inp.max_velocity = {3.14, 3.14};
            inp.min_velocity = std::array<double, 2>{0.0, -3.14};
            inp.current_velocity = {2.0, 0.0};
            inp.target_position = {0.25, 0.05};
            inp.target_velocity = {2.0, 0.0};
            CHECK( otg.calculate(inp, traj_pos) == Result::Working );

            inp.max_velocity = {0.0, 3.14};
            inp.min_velocity = std::array<double, 2>{-3.14, -3.14};
            inp.current_velocity = {-2.0, 0.0};
            inp.target_position = {-0.25, 0.05};
            inp.target_velocity = {-2.0, 0.0};
            CHECK( otg.calculate(inp, traj_neg) == Result::Working );
            CHECK( traj_neg.get_duration() == doctest::Approx(traj_pos.get_duration()) );
        }
    }

    SUBCASE("R2-4-third-order-asymmetric-zero-velocity-and-accel-upper-bound") {
        // 3rd-order Position asymmetric zero velocity limit (both vMin==0 and mirror vMax==0)
        for (const int sgn : {1, -1}) {
            const double vM = (sgn > 0) ? 3.14 : 0.0;
            const double vN = (sgn > 0) ? 0.0 : -3.14;
            const double aM = (sgn > 0) ? 15.7 : 8.0;
            const double aN = (sgn > 0) ? -8.0 : -15.7;

            Profile pin;
            pin.set_boundary(0.0, sgn * 2.0, sgn * 3.0, sgn * 0.20, sgn * 1.5, sgn * (-2.0));
            pin.brake.duration = 0.0;
            pin.accel.duration = 0.0;
            PositionThirdOrderStep1 s1 {0.0, sgn * 2.0, sgn * 3.0, sgn * 0.20, sgn * 1.5, sgn * (-2.0), vM, vN, aM, aN, 1750.0};
            Block blk;
            REQUIRE( s1.get_profile(pin, blk) );
            REQUIRE( blk.a.has_value() );
            CHECK( std::isinf(blk.a->right) );
            CHECK( blk.a->left > blk.t_min );

            const double t_mid = 0.5 * (blk.t_min + blk.a->left);
            const double t_over = blk.a->left + 0.05;

            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.max_velocity = {vM, 3.14};
            inp.min_velocity = std::array<double, 2>{vN, -3.14};
            inp.max_acceleration = {aM, 15.7};
            inp.min_acceleration = std::array<double, 2>{aN, -15.7};
            inp.max_jerk = {1750.0, 1750.0};
            inp.current_velocity = {sgn * 2.0, 0.0};
            inp.current_acceleration = {sgn * 3.0, 0.0};
            inp.target_position = {sgn * 0.20, 0.0};
            inp.target_velocity = {sgn * 1.5, 0.0};
            inp.target_acceleration = {sgn * (-2.0), 0.0};

            inp.minimum_duration = t_mid;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(t_mid) );
            std::array<double, 2> pf, vf, af;
            traj.at_time(traj.get_duration(), pf, vf, af);
            CHECK( pf[0] == doctest::Approx(inp.target_position[0]) );
            CHECK( vf[0] == doctest::Approx(inp.target_velocity[0]) );
            CHECK( af[0] == doctest::Approx(inp.target_acceleration[0]) );

            inp.minimum_duration = t_over;
            CHECK( otg.calculate(inp, traj) == Result::ErrorZeroLimits );

            // Unbounded above (|pd| > |dp_stop_go|): T = 5.0 succeeds
            inp.target_position[0] = sgn * 1.0;
            inp.minimum_duration = 5.0;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(5.0) );
        }
        // 3rd-order Velocity asymmetric zero acceleration limit (both aMin==0 and mirror aMax==0)
        for (const int sgn : {1, -1}) {
            const double aM = (sgn > 0) ? 10.0 : 0.0;
            const double aN = (sgn > 0) ? 0.0 : -10.0;

            Profile pin;
            pin.set_boundary_for_velocity(0.0, 0.0, sgn * 6.0, sgn * 0.25, sgn * 6.0);
            pin.brake.duration = 0.0;
            pin.accel.duration = 0.0;
            VelocityThirdOrderStep1 s1 {0.0, sgn * 6.0, sgn * 0.25, sgn * 6.0, aM, aN, 100.0};
            Block blk;
            REQUIRE( s1.get_profile(pin, blk) );
            REQUIRE( blk.a.has_value() );
            CHECK( std::isinf(blk.a->right) );

            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.max_acceleration = {aM, 10.0};
            inp.min_acceleration = std::array<double, 2>{aN, -10.0};
            inp.max_jerk = {100.0, 100.0};
            inp.current_acceleration = {sgn * 6.0, 0.0};
            inp.target_velocity = {sgn * 0.25, 0.0};
            inp.target_acceleration = {sgn * 6.0, 0.0};

            const double t_mid = 0.5 * (blk.t_min + blk.a->left);
            inp.minimum_duration = t_mid;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(t_mid) );

            inp.minimum_duration = blk.a->left + 0.05;
            CHECK( otg.calculate(inp, traj) == Result::ErrorZeroLimits );

            inp.target_velocity[0] = sgn * 1.0;
            inp.minimum_duration = 5.0;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() == doctest::Approx(5.0) );
        }
    }

    SUBCASE("R2-5-phase-sync-effective-limits-and-permutation-invariance") {
        // Discrete tie permutation invariance: (3.831, 3.829) vs (3.829, 3.831)
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> tA, tB;
            inp.synchronization = Synchronization::Phase;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {15.0, 15.0};
            inp.max_jerk = {1500.0, 1500.0};
            inp.target_position = {3.831, 3.829};
            CHECK( otg.calculate(inp, tA) == Result::Working );
            const auto pA = tA.get_profiles()[0];
            CHECK( array_eq(pA[0].t, pA[1].t) );

            inp.target_position = {3.829, 3.831};
            CHECK( otg.calculate(inp, tB) == Result::Working );
            const auto pB = tB.get_profiles()[0];
            CHECK( array_eq(pB[0].t, pB[1].t) );
            CHECK( tA.get_duration() == doctest::Approx(tB.get_duration()) );
        }
        // Marvin M6 J4+J3 non-uniform limits under Continuous + minimum_duration and Mixed Time+Phase
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::Phase;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {15.5, 15.5};
            inp.max_jerk = {1750.0, 1550.0};
            inp.target_position = {1.01, 1.00};
            inp.minimum_duration = 1.0;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const auto profs = traj.get_profiles()[0];
            CHECK( array_eq(profs[0].t, profs[1].t) );
            std::array<double, 2> pm;
            traj.at_time(0.37 * traj.get_duration(), pm);
            CHECK( std::abs(pm[0] / 1.01 - pm[1] / 1.00) < 1e-9 );
        }
        {
            Ruckig<3> otg {0.005};
            InputParameter<3> inp;
            Trajectory<3> traj;
            inp.per_dof_synchronization = std::array<Synchronization, 3>{Synchronization::Time, Synchronization::Phase, Synchronization::Phase};
            inp.max_velocity = {3.14, 3.14, 3.14};
            inp.max_acceleration = {7.8, 15.5, 15.5};
            inp.max_jerk = {1500.0, 1750.0, 1550.0};
            inp.target_position = {2.5, 1.01, 1.00};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const auto profs = traj.get_profiles()[0];
            CHECK( array_eq(profs[1].t, profs[2].t) );
        }
        // Negative ratio + asymmetric limits + Discrete + minimum_duration + axis permutation
        {
            Ruckig<3> otg {0.005};
            InputParameter<3> inp;
            Trajectory<3> t1, t2;
            inp.synchronization = Synchronization::Phase;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.max_velocity = {3.14, 3.14, 3.14};
            inp.min_velocity = std::array<double, 3>{-3.14, -1.5, -3.14};
            inp.max_acceleration = {15.5, 15.5, 7.8};
            inp.min_acceleration = std::array<double, 3>{-15.5, -6.0, -7.8};
            inp.max_jerk = {1750.0, 1550.0, 1500.0};
            inp.target_position = {1.0, -0.8, 0.5};
            inp.minimum_duration = 1.2;
            CHECK( otg.calculate(inp, t1) == Result::Working );
            const auto p1 = t1.get_profiles()[0];
            CHECK( array_eq(p1[0].t, p1[1].t) );
            CHECK( array_eq(p1[0].t, p1[2].t) );

            InputParameter<3> inp_swap = inp;
            std::swap(inp_swap.min_velocity->at(0), inp_swap.min_velocity->at(1));
            std::swap(inp_swap.min_acceleration->at(0), inp_swap.min_acceleration->at(1));
            std::swap(inp_swap.max_jerk[0], inp_swap.max_jerk[1]);
            std::swap(inp_swap.target_position[0], inp_swap.target_position[1]);
            CHECK( otg.calculate(inp_swap, t2) == Result::Working );
            const auto p2 = t2.get_profiles()[0];
            CHECK( array_eq(p2[0].t, p2[1].t) );
            CHECK( array_eq(p2[0].t, p2[2].t) );
            CHECK( t1.get_duration() == doctest::Approx(t2.get_duration()) );

            // 2nd-order Position asymmetric Phase sync
            inp.max_jerk.fill(inf);
            Trajectory<3> t_2nd;
            CHECK( otg.calculate(inp, t_2nd) == Result::Working );
            std::array<double, 3> pm;
            t_2nd.at_time(0.37 * t_2nd.get_duration(), pm);
            CHECK( std::abs(pm[0] / 1.0 - pm[1] / (-0.8)) < 1e-6 );
            CHECK( std::abs(pm[0] / 1.0 - pm[2] / 0.5) < 1e-6 );
        }
    }

    SUBCASE("R2-6-time-if-necessary-discrete-and-minimum-duration") {
        // Velocity E-stop with TimeIfNecessary + Discrete: every DoF stops on an exact multiple of dt
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.max_acceleration = {7.8, 15.5};
            inp.max_jerk = {1500.0, 1750.0};
            inp.current_velocity = {2.5, 1.0};
            inp.target_velocity = {0.0, 0.0};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const auto profs = traj.get_profiles()[0];
            const double d0 = profs[0].t_sum.back() + profs[0].brake.duration;
            const double d1 = profs[1].t_sum.back() + profs[1].brake.duration;
            CHECK( traj.get_duration() == doctest::Approx(0.330) );
            CHECK( d0 == doctest::Approx(0.330) );
            CHECK( d1 == doctest::Approx(0.075) );
            CHECK( std::abs(d0 - std::round(d0 / 0.005) * 0.005) < 1e-9 );
            CHECK( std::abs(d1 - std::round(d1 / 0.005) * 0.005) < 1e-9 );
        }
        // Position mixed vf=(0, 1) with TimeIfNecessary + Discrete
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {7.8, 15.5};
            inp.max_jerk = {1500.0, 1750.0};
            inp.target_position = {2.0, 0.5};
            inp.target_velocity = {0.0, 1.0};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const auto profs = traj.get_profiles()[0];
            const double d0 = profs[0].t_sum.back() + profs[0].brake.duration;
            const double d1 = profs[1].t_sum.back() + profs[1].brake.duration;
            CHECK( d0 == doctest::Approx(traj.get_duration()) );
            CHECK( d1 == doctest::Approx(traj.get_duration()) );
            CHECK( std::abs(d0 - std::round(d0 / 0.005) * 0.005) < 1e-9 );
        }
        // Position TimeIfNecessary + minimum_duration (Continuous and Discrete) + 1-DoF Discrete
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {15.5, 15.5};
            inp.max_jerk = {1750.0, 1750.0};
            inp.target_position = {1.0, 0.2};
            inp.minimum_duration = 2.0;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const auto profs_c = traj.get_profiles()[0];
            CHECK( profs_c[0].t_sum.back() == doctest::Approx(2.0) );
            CHECK( profs_c[1].t_sum.back() == doctest::Approx(2.0) );

            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.minimum_duration = 1.002;
            CHECK( otg.calculate(inp, traj) == Result::Working );
            const auto profs_d = traj.get_profiles()[0];
            CHECK( traj.get_duration() == doctest::Approx(1.005) );
            CHECK( profs_d[0].t_sum.back() == doctest::Approx(1.005) );
            CHECK( profs_d[1].t_sum.back() == doctest::Approx(1.005) );
        }
        {
            Ruckig<1> otg1 {0.005};
            InputParameter<1> inp1;
            Trajectory<1> traj1;
            inp1.synchronization = Synchronization::TimeIfNecessary;
            inp1.duration_discretization = DurationDiscretization::Discrete;
            inp1.max_velocity = {3.14};
            inp1.max_acceleration = {7.8};
            inp1.max_jerk = {1500.0};
            inp1.target_position = {1.0};
            CHECK( otg1.calculate(inp1, traj1) == Result::Working );
            const double d0 = traj1.get_profiles()[0][0].t_sum.back();
            CHECK( d0 == doctest::Approx(traj1.get_duration()) );
            CHECK( std::abs(d0 - std::round(d0 / 0.005) * 0.005) < 1e-9 );
        }
        // 1st-order Position, 2nd-order Position, and 2nd-order Velocity with TimeIfNecessary
        // and non-zero target_velocity/target_acceleration must synchronize (no post-completion drift)
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            std::array<double, 2> p{}, v{}, a{};
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.max_velocity = {2.0, 2.0};
            inp.max_acceleration = {inf, inf};
            inp.max_jerk = {inf, inf};
            inp.target_position = {0.2, 2.0};
            inp.target_velocity = {1.0, 0.0};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p[0] == doctest::Approx(0.2) );
            CHECK( p[1] == doctest::Approx(2.0) );
        }
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            std::array<double, 2> p{}, v{}, a{};
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.max_velocity = {5.0, 5.0};
            inp.max_acceleration = {10.0, 10.0};
            inp.max_jerk = {inf, inf};
            inp.target_position = {0.2, 5.0};
            inp.target_velocity = {0.0, 0.0};
            inp.target_acceleration = {5.0, 0.0};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( p[0] == doctest::Approx(0.2) );
            CHECK( v[0] == doctest::Approx(0.0) );
            CHECK( p[1] == doctest::Approx(5.0) );
        }
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            std::array<double, 2> p{}, v{}, a{};
            inp.control_interface = ControlInterface::Velocity;
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.max_acceleration = {10.0, 10.0};
            inp.max_jerk = {inf, inf};
            inp.current_velocity = {1.0, 10.0};
            inp.target_velocity = {0.0, 0.0};
            inp.target_acceleration = {5.0, 0.0};
            CHECK( otg.calculate(inp, traj) == Result::Working );
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK( v[0] == doctest::Approx(0.0) );
            CHECK( v[1] == doctest::Approx(0.0) );
        }
    }

    SUBCASE("R2-7-position-extremum-citardauq-cancellation") {
        Profile pr;
        pr.brake.duration = 0.0;
        pr.accel.duration = 0.0;
        pr.t = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        pr.t_sum = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        pr.j = {1e-6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        pr.a[0] = 1e6;
        pr.v[0] = -1e-2;
        pr.p[0] = 0.0;
        for (size_t i = 0; i < 7; ++i) {
            std::tie(pr.p[i + 1], pr.v[i + 1], pr.a[i + 1]) = integrate(pr.t[i], pr.p[i], pr.v[i], pr.a[i], pr.j[i]);
        }
        pr.pf = pr.p.back();
        const Bound ext = pr.get_position_extrema();
        const double t_true = 1e-8;
        const double p_true = std::get<0>(integrate(t_true, pr.p[0], pr.v[0], pr.a[0], pr.j[0]));
        CHECK( std::abs(ext.t_min - t_true) < 1e-14 );
        CHECK( std::abs(ext.min - p_true) < 1e-16 );
    }
}

TEST_CASE("regression-r3-industrial-audit") {
    constexpr double inf = std::numeric_limits<double>::infinity();

    SUBCASE("P0-1-phase-sync-anchor-envelope-and-brake-proportionality") {
        auto run_case = [](double scale, double sgn0, double sgn1, bool swap_axes, double r1) {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::Phase;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {scale * sgn0 * 0.2, scale * sgn1 * r1 * 0.2};
            inp.current_velocity = {scale * sgn0 * 2.0, scale * sgn1 * r1 * 2.0};
            inp.target_velocity = {0.0, 0.0};
            inp.current_acceleration = {scale * sgn0 * 5.0, scale * sgn1 * r1 * 5.0};
            inp.target_acceleration = {0.0, 0.0};
            inp.max_velocity = {scale * 2.2, scale * r1 * 3.0};
            inp.max_acceleration = {scale * 10.0, scale * r1 * 10.0};
            inp.max_jerk = {scale * 100.0, scale * r1 * 30.0};
            if (swap_axes) {
                std::swap(inp.target_position[0], inp.target_position[1]);
                std::swap(inp.current_velocity[0], inp.current_velocity[1]);
                std::swap(inp.current_acceleration[0], inp.current_acceleration[1]);
                std::swap(inp.max_velocity[0], inp.max_velocity[1]);
                std::swap(inp.max_acceleration[0], inp.max_acceleration[1]);
                std::swap(inp.max_jerk[0], inp.max_jerk[1]);
            }
            REQUIRE( otg.validate_input<false>(inp, true, true) );
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const auto all_p = traj.get_profiles();
            for (size_t d = 0; d < 2; ++d) {
                const auto& pr = all_p[0][d];
                const double v_hi = inp.max_velocity[d];
                const double j_lim = inp.max_jerk[d];
                const double v_init_max = (pr.a[0] > 0.0) ? (pr.v[0] + pr.a[0] * pr.a[0] / (2.0 * j_lim)) : pr.v[0];
                const double v_init_min = (pr.a[0] < 0.0) ? (pr.v[0] - pr.a[0] * pr.a[0] / (2.0 * j_lim)) : pr.v[0];
                const double v_u01 = std::max(v_hi, v_init_max);
                const double v_l01 = std::min(-v_hi, v_init_min);
                const double tol_u = 1e-8 * std::max(1.0, std::abs(v_u01));
                const double tol_l = 1e-8 * std::max(1.0, std::abs(v_l01));
                CHECK( pr.v[1] <= v_u01 + tol_u );
                CHECK( pr.v[2] <= v_u01 + tol_u );
                CHECK( pr.v[1] >= v_l01 - tol_l );
                CHECK( pr.v[2] >= v_l01 - tol_l );
                for (size_t k = 3; k <= 6; ++k) {
                    const double tol = 1e-8 * std::max(1.0, std::abs(v_hi));
                    CHECK( pr.v[k] <= v_hi + tol );
                    CHECK( pr.v[k] >= -v_hi - tol );
                }
            }
            return traj.get_duration();
        };

        const double d_a = run_case(1.0, 1.0, 1.0, false, 1.0);
        const double d_b = run_case(1.0, 1.0, 1.0, true, 1.0);
        CHECK( d_a == doctest::Approx(d_b).epsilon(1e-12) );
        run_case(1.0, -1.0, -1.0, false, 1.0);
        run_case(1.0, 1.0, -1.0, false, 1.0);
        run_case(1.0, -1.0, 1.0, true, 0.5);
        run_case(1000.0, 1.0, 1.0, false, 1.0);
        run_case(1000.0, 1.0, -1.0, true, 0.5);

        // Marvin M6 J1(Time) + J4/J3(Phase) mixed sync near velocity saturation
        {
            Ruckig<3> otg {0.005};
            InputParameter<3> inp;
            Trajectory<3> traj;
            inp.per_dof_synchronization = std::array<Synchronization, 3>{Synchronization::Time, Synchronization::Phase, Synchronization::Phase};
            inp.max_velocity = {3.14, 3.14, 3.14};
            inp.max_acceleration = {7.8, 15.5, 15.5};
            inp.max_jerk = {1500.0, 1750.0, 1550.0};
            const double r = 0.99;
            inp.current_velocity = {0.0, 3.09, 3.09 * r};
            inp.current_acceleration = {0.0, 13.2, 13.2 * r};
            inp.target_position = {2.5, 0.4, 0.4 * r};
            REQUIRE( otg.validate_input<false>(inp, true, true) );
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const auto all_p = traj.get_profiles();
            const double v_j4_init_max = 3.09 + 13.2 * 13.2 / (2.0 * 1750.0);
            const double v_j4_bound = std::max(3.14, v_j4_init_max) + 1e-8;
            CHECK( all_p[0][1].v[1] <= v_j4_bound );
            CHECK( all_p[0][1].v[2] <= v_j4_bound );
        }

        // Equal brake durations with non-proportional brake jerks must fall back from Phase sync
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::Phase;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {1.0, 0.5};
            inp.current_velocity = {0.0, 0.0};
            inp.target_velocity = {0.0, 0.0};
            inp.current_acceleration = {6.0, 3.0};
            inp.target_acceleration = {0.0, 0.0};
            inp.max_velocity = {10.0, 5.0};
            inp.max_acceleration = {1.0, 1.0};
            inp.max_jerk = {100.0, 40.0};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const auto ap = traj.get_profiles();
            CHECK( ap[0][0].brake.duration > 0.0 );
            CHECK( ap[0][1].brake.duration > 0.0 );
            CHECK( !array_eq(ap[0][0].t, ap[0][1].t) );
        }
    }

    SUBCASE("P0-2-antisymmetric-short-root-and-count3-mixed-seam") {
        // Marvin M6 antisymmetric cases where single Newton step previously dropped a short root
        // or produced a bogus zero-width [t_long, t_long] block / Discrete -111 failure
        const std::array<std::array<double, 5>, 3> cases {{
            {0.000120012, -4.8127, 3.14, 7.8, 1500.0},
            {0.00107685, -7.14942, 3.14, 7.8, 1500.0},
            {0.00110562, -7.40648, 3.14, 7.8, 1500.0},
        }};
        for (const auto& c : cases) {
            const double v = c[0], a = c[1], vM = c[2], aM = c[3], jM = c[4];
            Profile pin;
            pin.brake.duration = 0.0;
            pin.accel.duration = 0.0;
            pin.set_boundary(0.0, v, a, 0.0, -v, a);
            PositionThirdOrderStep1 s1(0.0, v, a, 0.0, -v, a, vM, -vM, aM, -aM, jM);
            Block blk;
            REQUIRE( s1.get_profile(pin, blk) );
            CHECK( blk.t_min < 1e-3 );
            CHECK( blk.a.has_value() );
            if (blk.a) {
                CHECK( std::abs(blk.a->right - blk.a->left) > 1e-3 );
            }

            Ruckig<1> otg {0.005};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {0.0};
            inp.current_velocity = {v};
            inp.target_velocity = {-v};
            inp.current_acceleration = {a};
            inp.target_acceleration = {a};
            inp.max_velocity = {vM};
            inp.max_acceleration = {aM};
            inp.max_jerk = {jM};
            inp.duration_discretization = DurationDiscretization::Discrete;
            CHECK( otg.calculate(inp, traj) == Result::Working );
        }
    }

    SUBCASE("P1-A-large-limit-relative-tolerance-ge-16384") {
        for (const auto& jm : std::array<std::pair<double, double>, 2>{{{25000.0, 17000.0}, {60000.0, 40000.0}}}) {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::Phase;
            inp.max_velocity = {5000.0, 5000.0};
            inp.max_acceleration = {100000.0, 100000.0};
            inp.max_jerk = {jm.first, jm.second};
            inp.target_position = {10.0, 10.0};
            inp.minimum_duration = 1.0;
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const auto ap = traj.get_profiles();
            CHECK( array_eq(ap[0][0].t, ap[0][1].t) );
        }

        const double L = 25000.0;
        const double V_OVER = L * (1.0 + 1e-6);
        {
            Profile p;
            p.set_boundary_for_velocity(0.0, 0.0, 0.0, 2.5, 0.0);
            p.t = {0.01, 0.0, 0.01, 0.0, 0.0, 0.0, 0.0};
            CHECK( p.check_for_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.02, L, 500.0, -500.0, L) );
            CHECK( !p.check_for_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.02, V_OVER, 500.0, -500.0, L) );
        }
        {
            VelocitySecondOrderStep2 s2(0.01, 0.0, 0.01 * L, L, -L);
            Profile p;
            p.set_boundary_for_velocity(0.0, 0.0, 0.0, 0.01 * L, 0.0);
            CHECK( s2.get_profile(p) );
            CHECK( !p.check_for_second_order_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.01, V_OVER, L, -L) );
            CHECK( !p.check_for_second_order_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.01, 1e-6, 0.0, 0.0) );
        }
        {
            Profile p;
            p.set_boundary(0.0, 0.0, 0.0, 2.0 * L * 1e-6, 0.0, 0.0);
            p.t = {0.01, 0.0, 0.01, 0.0, 0.01, 0.0, 0.01};
            CHECK( p.check_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.04, L, 1e5, -1e5, 1e5, -1e5, L) );
            CHECK( !p.check_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.04, V_OVER, 1e5, -1e5, 1e5, -1e5, L) );
        }
        {
            PositionSecondOrderStep2 s2(0.02, 0.0, 0.0, L * 0.01 * 0.01, 0.0, 1e6, -1e6, L, -L);
            Profile p;
            p.set_boundary(0.0, 0.0, 0.0, L * 0.01 * 0.01, 0.0, 0.0);
            CHECK( s2.get_profile(p) );
            CHECK( !p.check_for_second_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.02, V_OVER, -L, 1e6, -1e6, L, -L) );
        }
        {
            PositionFirstOrderStep2 s2(0.01, 0.0, 0.01 * L, L, -L);
            Profile p;
            p.set_boundary(0.0, 0.0, 0.0, 0.01 * L, 0.0, 0.0);
            CHECK( s2.get_profile(p) );
            CHECK( !p.check_for_first_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.01, V_OVER, L, -L) );
            CHECK( !p.check_for_first_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(0.01, 1e-6, 0.0, 0.0) );
        }
    }

    SUBCASE("P1-B-extract-phase-control-zero-segments") {
        Ruckig<2> otg {0.005};
        Trajectory<2> traj;
        {
            InputParameter<2> inp;
            inp.synchronization = Synchronization::Phase;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {1.0, 1.0};
            inp.current_velocity = {0.0, 0.0};
            inp.target_velocity = {2.0, 2.0};
            inp.current_acceleration = {2.0, 2.0};
            inp.target_acceleration = {2.0, 2.0};
            inp.max_velocity = {10.0, 10.0};
            inp.max_acceleration = {2.0, 10.0};
            inp.max_jerk = {100.0, 10.0};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const auto ap = traj.get_profiles();
            CHECK( array_eq(ap[0][0].t, ap[0][1].t) );
        }
        {
            InputParameter<2> iv;
            iv.control_interface = ControlInterface::Velocity;
            iv.synchronization = Synchronization::Phase;
            iv.current_velocity = {1.0, 1.0};
            iv.target_velocity = {1.0, 1.0};
            iv.max_acceleration = {10.0, 1.0};
            iv.max_jerk = {inf, inf};
            CHECK( otg.calculate(iv, traj) == Result::Working );
        }
        {
            InputParameter<2> ip1;
            ip1.synchronization = Synchronization::Phase;
            ip1.current_position = {1.0, 1.0};
            ip1.target_position = {1.0, 1.0};
            ip1.max_velocity = {10.0, 1.0};
            ip1.max_acceleration = {inf, inf};
            ip1.max_jerk = {inf, inf};
            CHECK( otg.calculate(ip1, traj) == Result::Working );
        }
    }

    SUBCASE("P1-C-block-3A-3B-3C-and-count3") {
        auto make_p = [](double t, Profile::Direction dir) {
            Profile p;
            p.t = {0.0, 0.0, 0.0, t, 0.0, 0.0, 0.0};
            p.t_sum = {0.0, 0.0, 0.0, t, t, t, t};
            p.brake.duration = 0.0;
            p.accel.duration = 0.0;
            p.direction = dir;
            p.limits = Profile::ReachedLimits::NONE;
            p.control_signs = Profile::ControlSigns::UDDU;
            return p;
        };

        // 3A
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5 - 1e-13, Profile::Direction::UP);
            vp[1] = make_p(0.5, Profile::Direction::DOWN);
            vp[2] = make_p(1.2, Profile::Direction::UP);
            vp[3] = make_p(1.5, Profile::Direction::DOWN);
            vp[4] = make_p(2.0, Profile::Direction::DOWN);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 5 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            REQUIRE( b.a.has_value() );
            REQUIRE( b.b.has_value() );
            CHECK( b.a->left == 0.5 );
            CHECK( b.a->right == 1.2 );
            CHECK( b.b->left == 1.5 );
            CHECK( b.b->right == 2.0 );
            CHECK( !b.is_blocked(0.5) );
            CHECK( b.is_blocked(0.8) );
            CHECK( !b.is_blocked(1.2) );
        }
        // 3B exact: non-min opposite-direction seam pair removed as a pair, recovering a=[2.0, 3.0]
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(2.0, Profile::Direction::UP);
            vp[4] = make_p(3.0, Profile::Direction::DOWN);
            Block b;
            CHECK( !Block::calculate_block(b, vp, 5) );
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            REQUIRE( b.a.has_value() );
            CHECK_FALSE( b.b.has_value() );
            CHECK( b.a->left == 2.0 );
            CHECK( b.a->right == 3.0 );
            CHECK( !b.is_blocked(1.0) );
            CHECK( !b.is_blocked(1.5) );
            CHECK( b.is_blocked(2.5) );
        }
        // Double touching gap: both non-min opposite-direction seam pairs cancel cleanly (never blocks (1.0, 1.5))
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(1.5, Profile::Direction::UP);
            vp[4] = make_p(1.5 + 1e-13, Profile::Direction::DOWN);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 1 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            CHECK_FALSE( b.a.has_value() );
            CHECK_FALSE( b.b.has_value() );
            CHECK( !b.is_blocked(1.0) );
            CHECK( !b.is_blocked(1.25) );
            CHECK( !b.is_blocked(1.5) );

            // Flipped orientation variant (D at t_min, second seam D then U)
            vp[0] = make_p(0.5, Profile::Direction::DOWN);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(1.5, Profile::Direction::DOWN);
            vp[4] = make_p(1.5 + 1e-13, Profile::Direction::UP);
            cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 1 );
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            CHECK_FALSE( b.a.has_value() );
            CHECK_FALSE( b.b.has_value() );
        }
        // Duplicated t_min stays singular even when non-min seam has strictly smaller timestamp gap
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(1.0, Profile::Direction::UP);
            vp[1] = make_p(1.0 + 2e-13, Profile::Direction::DOWN);
            vp[2] = make_p(2.0, Profile::Direction::UP);
            vp[3] = make_p(2.0 + 1e-13, Profile::Direction::DOWN);
            vp[4] = make_p(3.0, Profile::Direction::UP);
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 1.0 );
            CHECK( !b.is_blocked(1.5) );
            CHECK( b.is_blocked(2.5) );
        }
        // count==5 with 3+1 odd non-min parity must fail closed (never pair-cancel onto 3)
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(2.0, Profile::Direction::UP);
            vp[4] = make_p(3.0, Profile::Direction::UP);
            Block b;
            CHECK_FALSE( Block::calculate_block(b, vp, 5) );
            size_t cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 4 );
            CHECK_FALSE( Block::calculate_block(b, vp, cnt) );

            // 3+1 odd parity with a separate same-direction fold must also fail closed (never fold onto 3)
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(2.0, Profile::Direction::UP);
            vp[4] = make_p(2.0 + 1e-13, Profile::Direction::UP);
            CHECK_FALSE( Block::calculate_block(b, vp, 5) );
            cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 4 );
            CHECK_FALSE( Block::calculate_block(b, vp, cnt) );

            // Tight 1e-14 triple cluster 3+1 odd parity must also fail closed
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-14, Profile::Direction::DOWN);
            vp[3] = make_p(1.0 + 2e-14, Profile::Direction::UP);
            vp[4] = make_p(2.0, Profile::Direction::UP);
            CHECK_FALSE( Block::calculate_block(b, vp, 5) );
            cnt = 5;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 4 );
            CHECK_FALSE( Block::calculate_block(b, vp, cnt) );
        }
        // count==7 over 4 clusters with 1 seam pair and 2 genuine same-direction folds preserves folds
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(2.0, Profile::Direction::UP);
            vp[4] = make_p(2.0 + 1e-13, Profile::Direction::UP);
            vp[5] = make_p(3.0, Profile::Direction::DOWN);
            vp[6] = make_p(3.0 + 1e-13, Profile::Direction::DOWN);
            size_t cnt = 7;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 5 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            CHECK( !b.is_blocked(1.5) );
            CHECK( !b.is_blocked(2.5) );
        }
        // count==6 and count==7 over 3 clusters with singular t_min dissolve seam pairs cleanly
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(1.5, Profile::Direction::UP);
            vp[4] = make_p(1.5 + 1e-13, Profile::Direction::UP);
            vp[5] = make_p(1.5 + 2e-13, Profile::Direction::DOWN);
            size_t cnt = 6;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 1 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            CHECK( !b.is_blocked(1.25) );

            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(1.5, Profile::Direction::UP);
            vp[4] = make_p(1.5 + 1e-13, Profile::Direction::DOWN);
            vp[5] = make_p(1.5 + 2e-13, Profile::Direction::UP);
            vp[6] = make_p(1.5 + 3e-13, Profile::Direction::DOWN);
            cnt = 7;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 1 );
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            CHECK( !b.is_blocked(1.25) );

            // count==7 with 1 same-direction interval [1.0, 1.5] + 2 opposite-direction seam pairs
            // (must cancel BOTH seam pairs through intermediate 3+1 odd parity, recovering [1.0, 1.5])
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::DOWN);
            vp[2] = make_p(1.5, Profile::Direction::DOWN);
            vp[3] = make_p(1.75, Profile::Direction::DOWN);
            vp[4] = make_p(1.75 + 1e-13, Profile::Direction::UP);
            vp[5] = make_p(2.75, Profile::Direction::UP);
            vp[6] = make_p(2.75 + 1e-13, Profile::Direction::DOWN);
            cnt = 7;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            CHECK( b.is_blocked(1.25) );
            CHECK( !b.is_blocked(2.25) );
            CHECK_FALSE( b.b.has_value() );
        }
        // count==7 over 5 clusters collapsing through 3B to a=[2.0, 3.0]
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.5, Profile::Direction::UP);
            vp[1] = make_p(1.0, Profile::Direction::UP);
            vp[2] = make_p(1.0 + 1e-13, Profile::Direction::DOWN);
            vp[3] = make_p(1.5, Profile::Direction::UP);
            vp[4] = make_p(1.5 + 1e-13, Profile::Direction::DOWN);
            vp[5] = make_p(2.0, Profile::Direction::UP);
            vp[6] = make_p(3.0, Profile::Direction::DOWN);
            size_t cnt = 7;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.5 );
            REQUIRE( b.a.has_value() );
            CHECK( b.a->left == 2.0 );
            CHECK( b.a->right == 3.0 );
        }
        // 3C
        {
            Block b;
            b.set_min_profile(make_p(0.5, Profile::Direction::UP));
            b.a = Block::Interval(make_p(2.0, Profile::Direction::UP), make_p(3.0, Profile::Direction::UP));
            b.b = Block::Interval(make_p(0.8, Profile::Direction::DOWN), make_p(1.2, Profile::Direction::DOWN));
            CHECK( b.get_profile(3.5).t_sum.back() == 3.0 );
            CHECK( b.get_profile(1.5).t_sum.back() == 1.2 );
            CHECK( b.get_profile(0.9).t_sum.back() == 0.5 );
        }
        // count==3 mixed seam dedup vs same-direction preserve
        {
            std::array<Profile, 10> vp;
            vp[0] = make_p(0.1, Profile::Direction::DOWN);
            vp[1] = make_p(0.5, Profile::Direction::UP);
            vp[2] = make_p(0.5 + 1e-13, Profile::Direction::DOWN);
            size_t cnt = 3;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 2 );
            Block b;
            REQUIRE( Block::calculate_block(b, vp, cnt) );
            CHECK( b.t_min == 0.1 );
            REQUIRE( b.a.has_value() );
            CHECK( b.a->left == 0.1 );
            CHECK( b.a->right == 0.5 );

            vp[0] = make_p(0.1, Profile::Direction::UP);
            vp[1] = make_p(0.5, Profile::Direction::UP);
            vp[2] = make_p(0.5 + 1e-13, Profile::Direction::UP);
            cnt = 3;
            Block::deduplicate_even_profiles(vp, cnt);
            CHECK( cnt == 3 );
        }
    }

    SUBCASE("P2-disabled-dof-and-trajectory-default-init") {
        Ruckig<2> otg {0.005};
        InputParameter<2> inp;
        Trajectory<2> traj;
        CHECK( traj.get_intermediate_durations()[0] == 0.0 );
        inp.enabled = {false, true};
        inp.max_velocity = {1.0, 1.0};
        inp.max_acceleration = {5.0, 5.0};
        inp.max_jerk = {20.0, 20.0};
        inp.target_position = {10.0, 1.0};
        REQUIRE( otg.calculate(inp, traj) == Result::Working );
        const auto ap = traj.get_profiles();
        CHECK( ap[0][0].direction == Profile::Direction::UP );
        CHECK( ap[0][0].limits == Profile::ReachedLimits::NONE );
        CHECK( ap[0][0].control_signs == Profile::ControlSigns::UDDU );
        CHECK( ap[0][0].to_string() == "UP_NONE_UDDU" );
    }

    SUBCASE("R4-adversarial-regressions") {
        // Vel3 Step2 catastrophic cancellation at large tf (dls_raw frame 3363 dof 12)
        {
            Ruckig<1> otg {0.005};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.max_acceleration = {90.0};
            inp.max_jerk = {2400.0};
            inp.current_velocity = {0.0};
            inp.current_acceleration = {0.0};
            inp.target_velocity = {-0.53424440600546896};
            inp.target_acceleration = {-90.0};
            for (const double tf : {2726.0, 2726.3, 2726.4676083645718, 2726.7, 2726.8, 2726.9}) {
                inp.minimum_duration = tf;
                REQUIRE( otg.calculate(inp, traj) == Result::Working );
                CHECK( traj.get_duration() == doctest::Approx(tf).epsilon(1e-12) );
            }
        }
        // Vel3 Step2 direct zero-jerk and exact t_min (a0 == af != 0) boundary
        {
            Profile p;
            p.set_boundary_for_velocity(0.0, 0.0, 0.0, 0.0, 0.0);
            VelocityThirdOrderStep2 s2_z(1.0, 0.0, 0.0, 0.0, 0.0, 1.0, -1.0, 0.0);
            CHECK( s2_z.get_profile(p) );

            p.set_boundary_for_velocity(0.0, 0.0, 2.0, 2.0, 2.0);
            VelocityThirdOrderStep2 s2_ca(1.0, 0.0, 2.0, 2.0, 2.0, 5.0, -5.0, 0.0);
            CHECK( s2_ca.get_profile(p) );

            VelocityThirdOrderStep1 s1(0.0, 2.0, 0.12, 2.0, 10.0, -10.0, 100.0);
            Profile pv;
            pv.brake.duration = 0.0;
            pv.accel.duration = 0.0;
            pv.set_boundary_for_velocity(0.0, 0.0, 2.0, 0.12, 2.0);
            Block bv;
            REQUIRE( s1.get_profile(pv, bv) );
            REQUIRE( bv.t_min == doctest::Approx(0.04).epsilon(1e-12) );
            VelocityThirdOrderStep2 s2_min(bv.t_min, 0.0, 2.0, 0.12, 2.0, 10.0, -10.0, 100.0);
            CHECK( s2_min.get_profile(pv) );
        }
        // Pos2 Step2 large-tf cancellation, aMax == aMin guard, and zero-accel cruise
        {
            Ruckig<1> otg {0.005};
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.max_velocity = {100.0};
            inp.max_acceleration = {90.0};
            inp.max_jerk = {inf};
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.target_position = {0.01};
            inp.target_velocity = {0.0};
            inp.minimum_duration = 2500.0;
            REQUIRE( otg.calculate(inp, traj) == Result::Working );

            Profile pp;
            pp.set_boundary(0.0, 0.0, 0.0, 1.0, 0.0, 0.0);
            PositionSecondOrderStep2 ps2_eq(1.0, 0.0, 0.0, 1.0, 0.0, 10.0, -10.0, 5.0, 5.0);
            CHECK( !ps2_eq.get_profile(pp) );

            pp.set_boundary(0.0, 1.0, 0.0, 1.0, 1.0, 0.0);
            PositionSecondOrderStep2 ps2_z(1.0, 0.0, 1.0, 1.0, 1.0, 10.0, -10.0, 0.0, 0.0);
            CHECK( ps2_z.get_profile(pp) );

            Block bp;
            pp.brake.duration = 0.0;
            pp.accel.duration = 0.0;
            PositionSecondOrderStep1 ps21_eq(0.0, 0.0, 1.0, 0.0, 10.0, -10.0, 5.0, 5.0);
            CHECK( !ps21_eq.get_profile(pp, bp) );
        }
        // P0-1 tiny-unit non-proportional brake jerks must fall back from Phase sync
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            const double s = 1e-10;
            inp.synchronization = Synchronization::Phase;
            inp.current_position = {0.0, 0.0};
            inp.target_position = {1.0 * s, 0.5 * s};
            inp.current_acceleration = {6.0 * s, 3.0 * s};
            inp.max_velocity = {10.0 * s, 5.0 * s};
            inp.max_acceleration = {1.0 * s, 1.0 * s};
            inp.max_jerk = {100.0 * s, 45.0 * s};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const auto ap = traj.get_profiles();
            CHECK( !array_eq(ap[0][0].t, ap[0][1].t) );
        }
        // Underflow-safe direct Step1/Step2 calls
        {
            Profile pp;
            pp.set_boundary(0.0, 0.0, 0.0, 1e-220, 0.0, 0.0);
            PositionThirdOrderStep2 ps3_tiny(1e-110, 0.0, 0.0, 0.0, 1e-220, 0.0, 0.0, 10.0, -10.0, 10.0, -10.0, 100.0);
            (void)ps3_tiny.get_profile(pp);

            Block bp;
            pp.brake.duration = 0.0;
            pp.accel.duration = 0.0;
            pp.set_boundary(0.0, 0.1, 0.1, 1.0, 0.2, 0.1);
            PositionThirdOrderStep1 ps1_tj(0.0, 0.1, 0.1, 1.0, 0.2, 0.1, 10.0, -10.0, 10.0, -10.0, 1e-200);
            CHECK( !ps1_tj.get_profile(pp, bp) );

            PositionThirdOrderStep2 ps3_tj(1.0, 0.0, 0.1, 0.1, 1.0, 0.2, 0.1, 10.0, -10.0, 10.0, -10.0, 1e-80);
            CHECK( !ps3_tj.get_profile(pp) );
        }
        // Block::calculate_block(4) scale-aware tolerance at large timestamps
        {
            auto make_p = [](double t, Profile::Direction dir) {
                Profile p;
                p.t = {0.0, 0.0, 0.0, t, 0.0, 0.0, 0.0};
                p.t_sum = {0.0, 0.0, 0.0, t, t, t, t};
                p.brake.duration = 0.0;
                p.accel.duration = 0.0;
                p.direction = dir;
                p.limits = Profile::ReachedLimits::NONE;
                p.control_signs = Profile::ControlSigns::UDDU;
                return p;
            };
            std::array<Profile, 10> vp;
            vp[0] = make_p(1000.0, Profile::Direction::UP);
            vp[1] = make_p(1000.0 + 1e-12, Profile::Direction::DOWN);
            vp[2] = make_p(1500.0, Profile::Direction::UP);
            vp[3] = make_p(2000.0, Profile::Direction::DOWN);
            Block b;
            REQUIRE( Block::calculate_block(b, vp, 4) );
            CHECK( b.t_min == 1000.0 );
            REQUIRE( b.a.has_value() );
            CHECK( b.a->left == 1500.0 );
            CHECK( b.a->right == 2000.0 );
        }
        // Pos3 Step2 large-tf regressions: zero-va pd<0 (dls_raw f=1746 d=0, f=5613 d=8)
        // and general non-zero boundary cruise-velocity fallback (dls_raw f=6558 d=0, m6 f=1081 d=3, f=2667 d=11)
        {
            Ruckig<1> otg {0.005};
            InputParameter<1> inp;
            Trajectory<1> traj;
            auto verify_traj = [&](double p0, double v0, double a0, double pf, double vf, double af,
                                   double vMax, double vMin, double aMax, double aMin, double jMax, double tf) {
                inp.current_position = {p0};
                inp.current_velocity = {v0};
                inp.current_acceleration = {a0};
                inp.target_position = {pf};
                inp.target_velocity = {vf};
                inp.target_acceleration = {af};
                inp.max_velocity = {vMax};
                inp.min_velocity = std::array<double, 1>{vMin};
                inp.max_acceleration = {aMax};
                inp.min_acceleration = std::array<double, 1>{aMin};
                inp.max_jerk = {jMax};
                inp.minimum_duration = tf;
                REQUIRE( otg.calculate(inp, traj) == Result::Working );
                CHECK( traj.get_duration() == doctest::Approx(tf).epsilon(1e-12) );
                std::array<double, 1> pe, ve, ae;
                traj.at_time(traj.get_duration(), pe, ve, ae);
                CHECK( pe[0] == doctest::Approx(pf).epsilon(1e-6).scale(1.0) );
                CHECK( ve[0] == doctest::Approx(vf).epsilon(1e-6).scale(1.0) );
                CHECK( ae[0] == doctest::Approx(af).epsilon(1e-6).scale(1.0) );
                const auto profs = traj.get_profiles();
                const auto& pr = profs[0][0];
                if (pr.t[3] > 0.0) {
                    CHECK( pr.a[3] == 0.0 );
                }
                for (double frac : {0.05, 0.25, 0.5, 0.75, 0.95}) {
                    const double t = pr.brake.duration + frac * (traj.get_duration() - pr.brake.duration);
                    std::array<double, 1> pt, vt, at;
                    traj.at_time(t, pt, vt, at);
                    CHECK( std::isfinite(pt[0]) );
                    CHECK( vt[0] >= vMin - 1e-8 );
                    CHECK( vt[0] <= vMax + 1e-8 );
                    CHECK( at[0] >= aMin - 1e-8 );
                    CHECK( at[0] <= aMax + 1e-8 );
                }
            };

            // Zero-va pd<0 (dls_raw f=1746 dof 0, f=5613 dof 8) and pd>0 symmetry
            verify_traj(1.09703382916615, 0.0, 0.0, 1.05281298470074, 0.0, 0.0, 3.14, -3.14, 60.0, -60.0, 1800.0, 3915.822052);
            verify_traj(1.05281298470074, 0.0, 0.0, 1.09703382916615, 0.0, 0.0, 3.14, -3.14, 60.0, -60.0, 1800.0, 3915.822052);
            verify_traj(-1.10586614714422, 0.0, 0.0, -1.10662025009489, 0.0, 0.0, 3.14, -3.14, 60.0, -60.0, 1800.0, 7552.531982);
            // General non-zero boundary with large tf (dls_raw f=6558 d=0, m6 f=1081 d=3, m6 f=2667 d=11)
            verify_traj(0.0, -0.272933, 46.704, -0.0101609, -2.03217, -53.4581, 3.14, -3.14, 60.0, -60.0, 1800.0, 5743.43);
            verify_traj(0.0, 0.25718, 5.90735, 0.00190342, 0.380684, 13.95, 3.14, -3.14, 15.5, -15.5, 1750.0, 6223.63);
            verify_traj(0.0, 0.0, 50.9133, 0.00101161, 0.202323, 14.13, 3.14, -3.14, 15.7, -15.7, 1750.0, 6590.74);
            // Asymmetric limits + large tf (both vMin==0 feasible and vMax==0 infeasible)
            verify_traj(0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.5, 0.0, 8.0, -12.0, 1200.0, 5000.0);
            verify_traj(0.0, 0.2, 1.0, 0.5, 0.1, -0.5, 2.5, 0.0, 8.0, -12.0, 1200.0, 4000.0);
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.current_acceleration = {0.0};
            inp.target_position = {-1.0};
            inp.target_velocity = {0.0};
            inp.target_acceleration = {0.0};
            inp.max_velocity = {2.5};
            inp.min_velocity = std::array<double, 1>{0.0};
            inp.max_acceleration = {8.0};
            inp.min_acceleration = std::array<double, 1>{-12.0};
            inp.max_jerk = {1200.0};
            inp.minimum_duration = 5000.0;
            CHECK( otg.calculate(inp, traj) != Result::Working );
        }
        // Hold-after-completion drift guard (TimeIfNecessary / Synchronization::None over large duration)
        {
            Ruckig<2> otg {0.005};
            InputParameter<2> inp;
            Trajectory<2> traj;
            inp.synchronization = Synchronization::TimeIfNecessary;
            inp.duration_discretization = DurationDiscretization::Discrete;
            inp.max_velocity = {3.14, 3.14};
            inp.max_acceleration = {60.0, 90.0};
            inp.max_jerk = {1800.0, 2400.0};
            inp.current_position = {1.0, 0.76469};
            inp.current_velocity = {0.0, 1.52312};
            inp.current_acceleration = {2000.0, -4.29843};
            inp.target_position = {0.9, 0.801085};
            inp.target_velocity = {0.0, 0.0};
            inp.target_acceleration = {0.0, 0.0};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            REQUIRE( traj.get_duration() > 1000.0 );
            std::array<double, 2> pe, ve, ae;
            traj.at_time(traj.get_duration(), pe, ve, ae);
            CHECK( pe[1] == doctest::Approx(0.801085).epsilon(1e-8).scale(1.0) );
            CHECK( ve[1] == 0.0 );
            CHECK( ae[1] == 0.0 );
            // Sample well beyond trajectory duration
            traj.at_time(traj.get_duration() + 10000.0, pe, ve, ae);
            CHECK( pe[0] == doctest::Approx(0.9).epsilon(1e-8).scale(1.0) );
            CHECK( pe[1] == doctest::Approx(0.801085).epsilon(1e-8).scale(1.0) );
            CHECK( ve[0] == 0.0 );
            CHECK( ve[1] == 0.0 );
            CHECK( ae[0] == 0.0 );
            CHECK( ae[1] == 0.0 );
            // Also verify Synchronization::None holds completed axis with zero drift
            inp.synchronization = Synchronization::None;
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            REQUIRE( traj.get_duration() > 1000.0 );
            traj.at_time(traj.get_duration(), pe, ve, ae);
            CHECK( pe[1] == doctest::Approx(0.801085).epsilon(1e-8).scale(1.0) );
            CHECK( ve[1] == 0.0 );
            CHECK( ae[1] == 0.0 );
            // Also verify Velocity mode hold with af == 0, vf != 0 preserves exact vf and a == 0
            inp.control_interface = ControlInterface::Velocity;
            inp.synchronization = Synchronization::Time;
            inp.current_velocity = {0.0, 0.5};
            inp.current_acceleration = {2000.0, -4.0};
            inp.target_velocity = {0.0, 1.25};
            inp.target_acceleration = {0.0, 0.0};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const double vd = traj.get_duration();
            std::array<double, 2> pe2, ve2, ae2;
            traj.at_time(vd, pe, ve, ae);
            traj.at_time(vd + 10000.0, pe2, ve2, ae2);
            CHECK( ve2[0] == 0.0 );
            CHECK( ae2[0] == 0.0 );
            CHECK( ve2[1] == 1.25 );
            CHECK( ae2[1] == 0.0 );
            CHECK( pe2[1] - pe[1] == doctest::Approx(12500.0).epsilon(1e-12).scale(1.0) );
        }
    }
}

TEST_CASE("phase2-core-surgical-regressions") {
    SUBCASE("ACC1-tmax-and-ACC0-boundary-recovery") {
        // Feasible ACC1 boundary case (t = t_max_acc1) previously returned -110 on all compilers
        Ruckig<1> otg;
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_position = {-0.8587591771236305};
        inp.current_velocity = {775.6431900234555};
        inp.current_acceleration = {72.09267359786969};
        inp.target_position = {72.66919389566669};
        inp.target_velocity = {-382.3830141170291};
        inp.target_acceleration = {-34.00562087284681};
        inp.max_velocity = {2147.974443270687};
        inp.min_velocity = std::array<double, 1>{-4984.455215898979};
        inp.max_acceleration = {89.76462582720627};
        inp.min_acceleration = std::array<double, 1>{-215.2263067547898};
        inp.max_jerk = {30.90370050539088};
        REQUIRE( otg.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_duration() == doctest::Approx(23.336042736324615).epsilon(1e-9) );
        std::array<double, 1> pe, ve, ae;
        traj.at_time(traj.get_duration(), pe, ve, ae);
        CHECK( pe[0] == doctest::Approx(72.66919389566669).epsilon(1e-8) );
        CHECK( ve[0] == doctest::Approx(-382.3830141170291).epsilon(1e-8) );
        CHECK( ae[0] == doctest::Approx(-34.00562087284681).epsilon(1e-8) );

        // Additional ACC1 t_max_acc1 case (adv_m2_i317)
        inp.current_position = {0.0};
        inp.current_velocity = {-5.7240584313834102};
        inp.current_acceleration = {-25.50044692966997};
        inp.target_position = {-0.51663367821574213};
        inp.target_velocity = {-1.629763026714294};
        inp.target_acceleration = {-8.8390806012095169};
        inp.max_velocity = {53.785951579039804};
        inp.min_velocity = std::array<double, 1>{-33.879416620253572};
        inp.max_acceleration = {94.408990504606166};
        inp.min_acceleration = std::array<double, 1>{-53.30556745951484};
        inp.max_jerk = {1367.5840555082552};
        REQUIRE( otg.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_duration() == doctest::Approx(0.23076001855475725).epsilon(1e-9) );

        // ACC0 boundary t=0 (af == aMax) and t = t_max_acc0 (a[3] == aMin)
        {
            const double aMax = 8.0, aMin = -6.0, jMax = 40.0;
            const double v0 = -1.0, a0 = 1.5;
            const double t0 = (aMax - a0) / jMax, t1 = 0.2;
            auto [p1, v1, a1] = integrate(t0, 0.0, v0, a0, jMax);
            auto [pf, vf, a_end] = integrate(t1, p1, v1, a1, 0.0);
            inp.current_position = {0.0}; inp.current_velocity = {v0}; inp.current_acceleration = {a0};
            inp.target_position = {pf}; inp.target_velocity = {vf}; inp.target_acceleration = {a_end};
            inp.max_velocity = {10.0}; inp.min_velocity = std::array<double, 1>{-10.0};
            inp.max_acceleration = {aMax}; inp.min_acceleration = std::array<double, 1>{aMin};
            inp.max_jerk = {jMax};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() <= (t0 + t1) * (1.0 + 1e-8) );
        }
        {
            const double aMax = 8.0, aMin = -6.0, jMax = 40.0;
            const double v0 = 0.5, a0 = 2.0, af = -1.0;
            const double t0 = (aMax - a0) / jMax, t1 = 0.15, t2 = (aMax - aMin) / jMax, t6 = (af - aMin) / jMax;
            double p = 0.0, v = v0, a = a0;
            std::tie(p, v, a) = integrate(t0, p, v, a, jMax);
            std::tie(p, v, a) = integrate(t1, p, v, a, 0.0);
            std::tie(p, v, a) = integrate(t2, p, v, a, -jMax);
            std::tie(p, v, a) = integrate(t6, p, v, a, jMax);
            inp.current_position = {0.0}; inp.current_velocity = {v0}; inp.current_acceleration = {a0};
            inp.target_position = {p}; inp.target_velocity = {v}; inp.target_acceleration = {af};
            inp.max_velocity = {10.0}; inp.min_velocity = std::array<double, 1>{-10.0};
            inp.max_acceleration = {aMax}; inp.min_acceleration = std::array<double, 1>{aMin};
            inp.max_jerk = {jMax};
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            CHECK( traj.get_duration() <= (t0 + t1 + t2 + t6) * (1.0 + 1e-8) );
        }
    }

    SUBCASE("block-scaled-count2-and-sorted-count4") {
        auto mk = [](double d, Profile::Direction dir) {
            Profile p {};
            p.t = {d, 0, 0, 0, 0, 0, 0};
            p.t_sum = {d, d, d, d, d, d, d};
            p.direction = dir;
            return p;
        };

        std::array<Profile, 10> v2 {};
        v2[0] = mk(1000.0, Profile::Direction::UP);
        v2[1] = mk(std::nextafter(1000.0, 1001.0), Profile::Direction::DOWN);
        Block b2;
        REQUIRE( Block::calculate_block(b2, v2, 2) );
        CHECK_FALSE( b2.a.has_value() );

        std::array<Profile, 10> v4 {};
        v4[0] = mk(1.0, Profile::Direction::DOWN);
        v4[1] = mk(0.5 + 1e-15, Profile::Direction::DOWN);
        v4[2] = mk(0.1, Profile::Direction::UP);
        v4[3] = mk(0.5, Profile::Direction::UP);
        Block b4;
        REQUIRE( Block::calculate_block(b4, v4, 4) );
        REQUIRE( b4.a.has_value() );
        CHECK( b4.t_min == doctest::Approx(0.1) );
        CHECK( b4.a->left == doctest::Approx(0.5) );
        CHECK( b4.a->right == doctest::Approx(1.0) );
    }

    SUBCASE("brake-dt-bounded-by-velocity-span") {
        const double v0 = -100.0, a0 = 2e5;
        const double vMin = 0.0, vMax = 1e-12;
        const double aMin = -1e5, aMax = 1e5, jMax = 1e4;
        BrakeProfile bp;
        bp.get_position_brake_trajectory(v0, a0, vMax, vMin, aMax, aMin, jMax);
        double p = 0.0, v = v0, a = a0;
        bp.finalize(p, v, a);
        const double v_at_z = v + (a > 0.0 ? a * a / (2.0 * jMax) : -a * a / (2.0 * jMax));
        // Previously +5.2e-9 from uncapped 16*eps*ref; capping dt_v keeps v_at_z <= vMax (1e-12)
        CHECK( v_at_z <= vMax );
        CHECK( std::isfinite(bp.duration) );
    }

    SUBCASE("extreme-asymmetric-acceleration-returns-duration-error") {
        Ruckig<1> otg;
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_position = {-50.03299199454367};
        inp.current_velocity = {-2145.153729348829};
        inp.current_acceleration = {-2933.3249167822};
        inp.target_position = {53.07987953307551};
        inp.target_velocity = {1063.207231296406};
        inp.target_acceleration = {-3655.249389792913};
        inp.max_velocity = {1710.23965756295};
        inp.min_velocity = std::array<double, 1>{-3250.470885931355};
        inp.max_acceleration = {0.005890688246995444};
        inp.min_acceleration = std::array<double, 1>{-9243.068332467645};
        inp.max_jerk = {1780007.750859698};
        CHECK( otg.calculate(inp, traj) == Result::ErrorTrajectoryDuration );
    }
}

template<typename T, size_t DOFs>
struct Phase2NoSizeVec {
    std::array<T, DOFs> data {};

    T& operator[](size_t i) { return data[i]; }
    const T& operator[](size_t i) const { return data[i]; }
    bool operator==(const Phase2NoSizeVec& rhs) const { return data == rhs.data; }
    bool operator!=(const Phase2NoSizeVec& rhs) const { return data != rhs.data; }
};

TEST_CASE("phase2-api-surgical-regressions") {
    SUBCASE("update-clears-did-section-change-on-error") {
        Ruckig<1> otg {0.1};
        InputParameter<1> inp;
        OutputParameter<1> out;
        inp.current_position = {0.0};
        inp.target_position = {0.0};
        inp.max_velocity = {1.0};
        inp.max_acceleration = {2.0};
        inp.max_jerk = {10.0};
        const Result r_ok = otg.update(inp, out);
        CHECK( r_ok == Result::Finished );
        CHECK( out.new_section == 1 );
        CHECK( out.did_section_change );

        InputParameter<1> bad = inp;
        bad.target_position = {std::numeric_limits<double>::quiet_NaN()};
        const Result r_err = otg.update(bad, out);
        CHECK( r_err == Result::ErrorInvalidInput );
        CHECK_FALSE( out.new_calculation );
        CHECK_FALSE( out.did_section_change );
    }

    SUBCASE("output-calculation-duration-default-zero") {
        OutputParameter<1> out;
        CHECK( out.calculation_duration == 0.0 );

        Ruckig<1> otg {0.01};
        InputParameter<1> bad;
        bad.max_velocity = {-1.0};
        CHECK( otg.update(bad, out) == Result::ErrorInvalidInput );
        CHECK( out.calculation_duration == 0.0 );
    }

    SUBCASE("input-operator-neq-ignores-velocity-pos-limits") {
        InputParameter<3> a;
        a.per_dof_control_interface = std::array<ControlInterface, 3>{
            ControlInterface::Position, ControlInterface::Velocity, ControlInterface::Position
        };
        InputParameter<3> b = a;
        b.max_position[1] = 123.0;
        b.min_position[1] = -456.0;
        CHECK_FALSE( a != b );

        b.max_position[1] = std::numeric_limits<double>::quiet_NaN();
        b.min_position[1] = -std::numeric_limits<double>::infinity();
        CHECK_FALSE( a != b );

        b.max_position[0] = 5.0;
        CHECK( a != b );
    }

    SUBCASE("nosize-vector-to-string-and-ruckig-throw") {
        RuckigThrow<3, Phase2NoSizeVec> otg {0.01};
        InputParameter<3, Phase2NoSizeVec> inp;
        OutputParameter<3, Phase2NoSizeVec> out;
        Trajectory<3, Phase2NoSizeVec> traj;
        for (size_t i = 0; i < 3; ++i) {
            inp.current_position[i] = 0.0;
            inp.target_position[i] = static_cast<double>(i + 1) * 0.5;
            inp.max_velocity[i] = 1.0;
            inp.max_acceleration[i] = 2.0;
            inp.max_jerk[i] = 10.0;
        }
        const std::string in_str = inp.to_string();
        const std::string out_str = out.to_string();
        CHECK_FALSE( in_str.empty() );
        CHECK_FALSE( out_str.empty() );
        CHECK( otg.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_duration() > 0.0 );
    }
}

TEST_CASE("random-discrete-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;

    std::uniform_int_distribution<int> position_discrete_dist(-1, 1);
    std::uniform_int_distribution<int> dynamic_discrete_dist(-1, 1);
    std::uniform_int_distribution<int> limit_discrete_dist(1, 2);

    Randomizer<DOFs, decltype(position_discrete_dist)> p { position_discrete_dist, seed };
    Randomizer<DOFs, decltype(dynamic_discrete_dist)> d { dynamic_discrete_dist, seed + 1 };
    Randomizer<DOFs, decltype(limit_discrete_dist)> l { limit_discrete_dist, seed + 2 };

    for (size_t i = 0; i < random_discrete_3; ++i) {
        if (i < random_discrete_3 / 2) {
            input.synchronization = Synchronization::Phase;
        } else {
            input.synchronization = Synchronization::Time;
        }

        p.fill(input.current_position);
        d.fill(input.current_velocity);
        d.fill(input.current_acceleration);
        p.fill(input.target_position);
        d.fill(input.target_velocity);
        d.fill(input.target_acceleration);
        l.fill(input.max_velocity, input.target_velocity);
        l.fill(input.max_acceleration, input.target_acceleration);
        l.fill(input.max_jerk);

        if (!ruckig.validate_input<false>(input)) {
            --i;
            continue;
        }

        check_calculation(ruckig, input);
    }
}

TEST_CASE("velocity-random-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;
    input.control_interface = ControlInterface::Velocity;

    Randomizer<DOFs, decltype(position_dist)> p { position_dist, seed + 3 };
    Randomizer<DOFs, decltype(dynamic_dist)> d { dynamic_dist, seed + 4 };
    Randomizer<DOFs, decltype(limit_dist)> l { limit_dist, seed + 5 };

    input.current_position = {0.0, 0.0, 0.0};

    for (size_t i = 0; i < velocity_random_3; ++i) {
        d.fill_or_zero(input.current_velocity, 0.9);
        d.fill_or_zero(input.current_acceleration, 0.8);
        d.fill_or_zero(input.target_velocity, 0.7);
        d.fill_or_zero(input.target_acceleration, 0.6);
        l.fill(input.max_acceleration, input.target_acceleration);
        l.fill(input.max_jerk);

        check_calculation(ruckig, input);
    }
}

TEST_CASE("velocity-random-discrete-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;
    input.control_interface = ControlInterface::Velocity;

    std::uniform_int_distribution<int> position_discrete_dist(-1, 1);
    std::uniform_int_distribution<int> dynamic_discrete_dist(-1, 1);
    std::uniform_int_distribution<int> limit_discrete_dist(1, 2);

    Randomizer<DOFs, decltype(position_discrete_dist)> p { position_discrete_dist, seed };
    Randomizer<DOFs, decltype(dynamic_discrete_dist)> d { dynamic_discrete_dist, seed + 1 };
    Randomizer<DOFs, decltype(limit_discrete_dist)> l { limit_discrete_dist, seed + 2 };

    for (size_t i = 0; i < velocity_random_discrete_3; ++i) {
        if (i < velocity_random_discrete_3 / 2) {
            input.synchronization = Synchronization::Phase;
        } else {
            input.synchronization = Synchronization::Time;
        }

        p.fill(input.current_position);
        d.fill(input.current_velocity);
        d.fill(input.current_acceleration);
        p.fill(input.target_position);
        d.fill(input.target_velocity);
        d.fill(input.target_acceleration);
        l.fill(input.max_velocity, input.target_velocity);
        l.fill(input.max_acceleration, input.target_acceleration);
        l.fill(input.max_jerk);

        if (!ruckig.validate_input<false>(input)) {
            --i;
            continue;
        }

        check_calculation(ruckig, input);
    }
}

TEST_CASE("velocity-second-random-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;
    input.control_interface = ControlInterface::Velocity;

    Randomizer<DOFs, decltype(position_dist)> p { position_dist, seed + 3 };
    Randomizer<DOFs, decltype(dynamic_dist)> d { dynamic_dist, seed + 4 };
    Randomizer<DOFs, decltype(limit_dist)> l { limit_dist, seed + 5 };
    Randomizer<DOFs, decltype(min_limit_dist)> min_l { min_limit_dist, seed + 6 };

    input.current_position = {0.0, 0.0, 0.0};
    // input.min_acceleration = {0.0, 0.0, 0.0}; // To "activate" std::optional

    for (size_t i = 0; i < velocity_second_random_3; ++i) {
        d.fill_or_zero(input.current_velocity, 0.9);
        d.fill_or_zero(input.current_acceleration, 0.8);
        d.fill_or_zero(input.target_velocity, 0.7);
        d.fill_or_zero(input.target_acceleration, 0.6);
        l.fill(input.max_acceleration, input.target_acceleration);
        // min_l.fill_min(*input.min_acceleration, input.target_acceleration);

        check_calculation(ruckig, input);
    }
}

TEST_CASE("random-3-high") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;

    Randomizer<DOFs, decltype(position_dist)> p { position_dist, seed + 3 };
    Randomizer<DOFs, decltype(dynamic_dist)> d { dynamic_dist, seed + 4 };
    Randomizer<DOFs, decltype(limit_dist_high)> l { limit_dist_high, seed + 5 };

    for (size_t i = 0; i < random_3_high; ++i) {
        p.fill(input.current_position);
        d.fill_or_zero(input.current_velocity, 0.1);
        d.fill_or_zero(input.current_acceleration, 0.1);
        p.fill(input.target_position);
        d.fill_or_zero(input.target_velocity, 0.1);
        d.fill_or_zero(input.target_acceleration, 0.1);
        l.fill(input.max_velocity, input.target_velocity);
        l.fill(input.max_acceleration, input.target_acceleration);
        l.fill(input.max_jerk);

        if (!ruckig.validate_input<false>(input)) {
            --i;
            continue;
        }

        check_calculation(ruckig, input);
    }
}

TEST_CASE("random-direction-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;

    Randomizer<DOFs, decltype(position_dist)> p { position_dist, seed + 3 };
    Randomizer<DOFs, decltype(dynamic_dist)> d { dynamic_dist, seed + 4 };
    Randomizer<DOFs, decltype(limit_dist)> l { limit_dist, seed + 5 };
    Randomizer<DOFs, decltype(min_limit_dist)> min_l { min_limit_dist, seed + 5 };

    // To "activate" std::optional
    input.min_velocity = StandardVector<double, DOFs> {0.0, 0.0, 0.0};
    input.min_acceleration = StandardVector<double, DOFs> {0.0, 0.0, 0.0};

    for (size_t i = 0; i < random_direction_3; ++i) {
        p.fill(input.current_position);
        d.fill_or_zero(input.current_velocity, 0.9);
        d.fill_or_zero(input.current_acceleration, 0.8);
        p.fill(input.target_position);
        d.fill_or_zero(input.target_velocity, 0.7);
        d.fill_or_zero(input.target_acceleration, 0.6);
        l.fill(input.max_velocity, input.target_velocity);
        l.fill(input.max_acceleration, input.target_acceleration);
        l.fill(input.max_jerk);
        min_l.fill_min(*input.min_velocity, input.target_velocity);
        min_l.fill_min(*input.min_acceleration, input.target_acceleration);

        if (!ruckig.validate_input<false>(input)) {
            --i;
            continue;
        }

        check_calculation(ruckig, input);
    }
}

TEST_CASE("position-random-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;

    Randomizer<DOFs, decltype(position_dist)> p { position_dist, seed + 3 };
    Randomizer<DOFs, decltype(dynamic_dist)> d { dynamic_dist, seed + 4 };
    Randomizer<DOFs, decltype(limit_dist)> l { limit_dist, seed + 5 };

    for (size_t i = 0; i < position_random_3; ++i) {
        if (i < position_random_3 / 2) {
            input.synchronization = Synchronization::Phase;
        } else {
            input.synchronization = Synchronization::Time;
        }

        if (i < position_random_3 / 20) {
            input.duration_discretization = DurationDiscretization::Discrete;
        } else {
            input.duration_discretization = DurationDiscretization::Continuous;
        }

        p.fill(input.current_position);
        d.fill_or_zero(input.current_velocity, 0.9);
        d.fill_or_zero(input.current_acceleration, 0.8);
        p.fill(input.target_position);
        d.fill_or_zero(input.target_velocity, 0.7);
        d.fill_or_zero(input.target_acceleration, 0.6);
        l.fill(input.max_velocity, input.target_velocity);
        l.fill(input.max_acceleration, input.target_acceleration);
        l.fill(input.max_jerk);

        // if (i % 1000 == 0) {
        //     const double factor = 1e3;
        //     for (size_t d = 0; d < DOFs; ++d) {
        //         input.current_position[d] *= factor;
        //         input.current_velocity[d] *= factor;
        //         input.current_acceleration[d] *= factor;
        //         input.target_position[d] *= factor;
        //         input.target_velocity[d] *= factor;
        //         input.target_acceleration[d] *= factor;
        //         input.max_velocity[d] *= factor;
        //         input.max_acceleration[d] *= factor;
        //         input.max_jerk[d] *= factor;
        //     }
        // }

        if (!ruckig.validate_input<false>(input)) {
            --i;
            continue;
        }

        check_calculation(ruckig, input);
    }
}

TEST_CASE("position-second-random-3") {
    const size_t DOFs = 3;
    RuckigThrow<DOFs> ruckig {0.005};
    InputParameter<DOFs> input;

    Randomizer<DOFs, decltype(position_dist)> p { position_dist, seed + 3 };
    Randomizer<DOFs, decltype(dynamic_dist)> d { dynamic_dist, seed + 4 };
    Randomizer<DOFs, decltype(limit_dist)> l { limit_dist, seed + 5 };

    for (size_t i = 0; i < position_second_random_3; ++i) {
        if (i < position_second_random_3 / 2) {
            input.synchronization = Synchronization::Phase;
        } else {
            input.synchronization = Synchronization::Time;
        }

        if (i < position_second_random_3 / 20) {
            input.duration_discretization = DurationDiscretization::Discrete;
        } else {
            input.duration_discretization = DurationDiscretization::Continuous;
        }

        p.fill(input.current_position);
        d.fill_or_zero(input.current_velocity, 0.9);
        d.fill_or_zero(input.current_acceleration, 0.8);
        p.fill(input.target_position);
        d.fill_or_zero(input.target_velocity, 0.7);
        d.fill_or_zero(input.target_acceleration, 0.6);
        l.fill(input.max_velocity, input.target_velocity);
        l.fill(input.max_acceleration, input.target_acceleration);

        if (!ruckig.validate_input<false>(input)) {
            --i;
            continue;
        }

        check_calculation(ruckig, input);
    }
}

TEST_CASE("phase3-scale-and-roots-regressions") {
    SUBCASE("roots-scale-invariance-and-noise-rejection") {
        // 1e-18 * (x-1)(x-2)(x-3) -> {1, 2, 3}
        {
            auto rs = roots::solve_cubic(1e-18, -6e-18, 11e-18, -6e-18);
            std::vector<double> got(rs.begin(), rs.end());
            REQUIRE( got.size() == 3 );
            CHECK( std::abs(got[0] - 1.0) <= 1e-12 );
            CHECK( std::abs(got[1] - 2.0) <= 1e-12 );
            CHECK( std::abs(got[2] - 3.0) <= 1e-12 );
        }
        // (x-1e-6)(x-2e-6)(x-3e-6) -> {1e-6, 2e-6, 3e-6}
        {
            auto rs = roots::solve_cubic(1.0, -6e-6, 11e-12, -6e-18);
            std::vector<double> got(rs.begin(), rs.end());
            REQUIRE( got.size() == 3 );
            CHECK( std::abs(got[0] - 1e-6) <= 1e-18 );
            CHECK( std::abs(got[1] - 2e-6) <= 1e-18 );
            CHECK( std::abs(got[2] - 3e-6) <= 1e-18 );
        }
        // Degenerate quadratic microscale: x^2 - 3e-6*x + 2e-12 -> {1e-6, 2e-6} and x^2 - 1e-18 -> {1e-9}
        {
            auto rq1 = roots::solve_cubic(0.0, 1.0, -3e-6, 2e-12);
            std::vector<double> g1(rq1.begin(), rq1.end());
            REQUIRE( g1.size() == 2 );
            CHECK( std::abs(g1[0] - 1e-6) <= 1e-18 );
            CHECK( std::abs(g1[1] - 2e-6) <= 1e-18 );

            auto rq2 = roots::solve_cubic(0.0, 1.0, 0.0, -1e-18);
            std::vector<double> g2(rq2.begin(), rq2.end());
            REQUIRE( g2.size() == 1 );
            CHECK( std::abs(g2[0] - 1e-9) <= 1e-21 );
        }
        // O(1) roots with tiny constant noise d = 1e-24 must still extract 0 cleanly without spurious roots
        {
            auto rn = roots::solve_cubic(1.0, -3.0, 2.0, 1e-24);
            std::vector<double> got(rn.begin(), rn.end());
            REQUIRE( got.size() == 3 );
            CHECK( got[0] == 0.0 );
            CHECK( std::abs(got[1] - 1.0) <= 1e-12 );
            CHECK( std::abs(got[2] - 2.0) <= 1e-12 );
        }
        // Microscale quartic: (x-1e-6)(x-2e-6)(x-3e-6)(x-4e-6)
        {
            const double q1 = 1e-6, q2 = 2e-6, q3 = 3e-6, q4 = 4e-6;
            auto rs = roots::solve_quart_monic(
                -(q1 + q2 + q3 + q4),
                q1 * q2 + q1 * q3 + q1 * q4 + q2 * q3 + q2 * q4 + q3 * q4,
                -(q1 * q2 * q3 + q1 * q2 * q4 + q1 * q3 * q4 + q2 * q3 * q4),
                q1 * q2 * q3 * q4
            );
            std::vector<double> got(rs.begin(), rs.end());
            REQUIRE( got.size() == 4 );
            CHECK( std::abs(got[0] - q1) <= 1e-16 );
            CHECK( std::abs(got[1] - q2) <= 1e-16 );
            CHECK( std::abs(got[2] - q3) <= 1e-16 );
            CHECK( std::abs(got[3] - q4) <= 1e-16 );
        }
        // Non-finite input must return empty sets
        {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            const double inf = std::numeric_limits<double>::infinity();
            auto rc = roots::solve_cubic(1.0, nan, 1.0, 0.0);
            CHECK( rc.begin() == rc.end() );
            auto rq = roots::solve_quart_monic(0.0, inf, 0.0, 0.0);
            CHECK( rq.begin() == rq.end() );
        }
    }

    SUBCASE("block-microscale-dedup-and-noise-preservation") {
        auto mk = [](double d, Profile::Direction dir) {
            Profile p {};
            p.t = {d, 0, 0, 0, 0, 0, 0};
            p.t_sum = {d, d, d, d, d, d, d};
            p.direction = dir;
            return p;
        };
        // 3 distinct sub-nanosecond durations preserve blocking interval [3e-10, 7e-10]
        {
            std::array<Profile, 10> v3 {};
            v3[0] = mk(1e-10, Profile::Direction::UP);
            v3[1] = mk(3e-10, Profile::Direction::DOWN);
            v3[2] = mk(7e-10, Profile::Direction::DOWN);
            size_t c3 = 3;
            Block::deduplicate_even_profiles(v3, c3);
            Block b3;
            CHECK( Block::calculate_block(b3, v3, c3) );
            CHECK( c3 == 3 );
            CHECK( b3.t_min == doctest::Approx(1e-10) );
            CHECK( b3.is_blocked(5e-10) );
        }
        // 5 distinct sub-nanosecond durations preserve both blocking intervals
        {
            std::array<Profile, 10> v5 {};
            v5[0] = mk(1.0e-10, Profile::Direction::UP);
            v5[1] = mk(2.5e-10, Profile::Direction::UP);
            v5[2] = mk(4.0e-10, Profile::Direction::UP);
            v5[3] = mk(6.0e-10, Profile::Direction::DOWN);
            v5[4] = mk(8.5e-10, Profile::Direction::DOWN);
            size_t c5 = 5;
            Block::deduplicate_even_profiles(v5, c5);
            Block b5;
            CHECK( Block::calculate_block(b5, v5, c5) );
            CHECK( c5 == 5 );
            CHECK( b5.is_blocked(3e-10) );
            CHECK( b5.is_blocked(7e-10) );
        }
        // Macro-scale group [0.0, 1e-13, 1.0] still collapses sub-1e-9 noise relative to t_scale=1.0
        {
            std::array<Profile, 10> vn {};
            vn[0] = mk(0.0, Profile::Direction::UP);
            vn[1] = mk(1e-13, Profile::Direction::DOWN);
            vn[2] = mk(1.0, Profile::Direction::DOWN);
            size_t cn = 3;
            Block::deduplicate_even_profiles(vn, cn);
            CHECK( cn == 2 );
        }
        // calculate_block(2): [0.0, 0.0] merges while [0.0, 1e-13] keeps its distinct interval
        {
            std::array<Profile, 10> bz {};
            bz[0] = mk(0.0, Profile::Direction::UP);
            bz[1] = mk(0.0, Profile::Direction::DOWN);
            Block b0;
            CHECK( Block::calculate_block(b0, bz, 2) );
            CHECK_FALSE( b0.a.has_value() );

            std::array<Profile, 10> bm {};
            bm[0] = mk(0.0, Profile::Direction::UP);
            bm[1] = mk(1e-13, Profile::Direction::DOWN);
            Block b1;
            CHECK( Block::calculate_block(b1, bm, 2) );
            CHECK( b1.a.has_value() );
            CHECK( b1.a->left == 0.0 );
            CHECK( b1.a->right == doctest::Approx(1e-13) );
        }
    }

    SUBCASE("subnormal-target-position-scaling") {
        Ruckig<1> otg {0.01};
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_position = {0.0};
        inp.target_position = {1e-308};
        inp.max_velocity = {2.0};
        inp.max_acceleration = {4.0};
        inp.max_jerk = {10.0};
        const auto res = otg.calculate(inp, traj);
        CHECK( res == Result::Working );
        const double dur = traj.get_duration();
        CHECK( std::isfinite(dur) );
        CHECK( dur > 0.0 );
        std::array<double, 1> p {}, v {}, a {};
        traj.at_time(dur, p, v, a);
        CHECK( std::isfinite(p[0]) );
        CHECK( std::isfinite(v[0]) );
        CHECK( std::isfinite(a[0]) );
        CHECK( std::abs(p[0] - 1e-308) <= 1e-314 );
        CHECK( std::abs(v[0]) <= 1e-12 );
        CHECK( std::abs(a[0]) <= 1e-12 );
    }
}

TEST_CASE("generalization-dofs-and-rates") {
    SUBCASE("dynamic-zero-dof-safety") {
        Ruckig<DynamicDOFs> otg {0, 0.01};
        InputParameter<DynamicDOFs> inp {0};
        OutputParameter<DynamicDOFs> out {0};
        Trajectory<DynamicDOFs> traj {0};

        CHECK( otg.validate_input<false>(inp) );
        CHECK( otg.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_duration() == 0.0 );
        CHECK( otg.update(inp, out) == Result::Finished );

        std::vector<double> p, v, a, j;
        size_t sec {99};
        traj.at_time(0.0, p, v, a, j, sec);
        CHECK( sec == 1 );
        traj.at_time(std::numeric_limits<double>::quiet_NaN(), p, v, a, j, sec);
        CHECK( sec == 0 );
        std::vector<double> times {0.0};
        std::vector<std::vector<double>> ps(1), vs(1), as(1);
        traj.at_times(times, ps, vs, as);
        std::vector<Bound> ext;
        traj.get_position_extrema(ext);
        CHECK( ext.empty() );
        CHECK_FALSE( traj.get_first_time_at_position(0, 0.0).has_value() );
        CHECK( otg.filter_intermediate_positions(inp, {}).empty() );
        inp.intermediate_positions.push_back({});
        CHECK( otg.filter_intermediate_positions(inp, {}).empty() );
        inp.intermediate_positions.clear();

        inp.duration_discretization = DurationDiscretization::Discrete;
        inp.minimum_duration = 0.055;
        CHECK( otg.calculate(inp, traj) == Result::Working );
        CHECK( traj.get_duration() == doctest::Approx(0.06) );
    }

    SUBCASE("high-dof-heterogeneous-mixed-sync") {
        const double inf = std::numeric_limits<double>::infinity();
        for (const size_t N : {size_t(16), size_t(23), size_t(32)}) {
            Ruckig<DynamicDOFs> otg {N, 0.001};
            InputParameter<DynamicDOFs> inp {N};
            Trajectory<DynamicDOFs> traj {N};
            inp.duration_discretization = (N == 23) ? DurationDiscretization::Discrete : DurationDiscretization::Continuous;
            std::vector<Synchronization> ps(N);
            std::vector<ControlInterface> pci(N);
            for (size_t d = 0; d < N; ++d) {
                const double sc = (d % 3 == 0) ? 1e-2 : ((d % 3 == 1) ? 1.0 : 1e2);
                ps[d] = static_cast<Synchronization>(d % 4);
                pci[d] = (d % 4 == 0) ? ControlInterface::Velocity : ControlInterface::Position;
                inp.enabled[d] = (d % 9 != 0);
                inp.current_position[d] = -0.2 * sc;
                inp.target_position[d] = 0.5 * sc * ((d % 2 == 0) ? 1.0 : -1.0);
                inp.current_velocity[d] = 0.0;
                inp.target_velocity[d] = (d % 4 == 0) ? (0.4 * sc) : 0.0;
                inp.current_acceleration[d] = 0.0;
                inp.target_acceleration[d] = 0.0;
                inp.max_velocity[d] = 2.0 * sc;
                inp.max_acceleration[d] = 4.0 * sc;
                inp.max_jerk[d] = (d % 7 == 0) ? inf : (20.0 * sc);
                if (d % 11 == 0 && pci[d] == ControlInterface::Position) {
                    inp.max_acceleration[d] = inf;
                    inp.max_jerk[d] = inf;
                }
            }
            inp.per_dof_synchronization = ps;
            inp.per_dof_control_interface = pci;
            REQUIRE( otg.calculate(inp, traj) == Result::Working );
            const double dur = traj.get_duration();
            CHECK( std::isfinite(dur) );
            CHECK( dur > 0.0 );
            if (inp.duration_discretization == DurationDiscretization::Discrete) {
                CHECK( std::abs(dur - std::round(dur / 0.001) * 0.001) <= 1e-9 * std::max(1.0, dur) );
            }
            const auto profs = traj.get_profiles();
            for (size_t d = 0; d < N; ++d) {
                if (!inp.enabled[d]) continue;
                const double sc = (d % 3 == 0) ? 1e-2 : ((d % 3 == 1) ? 1.0 : 1e2);
                if (pci[d] == ControlInterface::Position) {
                    CHECK( std::abs(profs[0][d].p.back() - inp.target_position[d]) <= 1e-6 * sc );
                } else {
                    CHECK( std::abs(profs[0][d].v.back() - inp.target_velocity[d]) <= 1e-6 * sc );
                }
            }
        }
    }

    SUBCASE("high-dof-fixed-vs-dynamic-parity") {
        constexpr size_t N = 16;
        auto fotg = std::make_unique<Ruckig<N>>(0.001);
        auto finp = std::make_unique<InputParameter<N>>();
        auto ftraj = std::make_unique<Trajectory<N>>();
        Ruckig<DynamicDOFs> dotg {N, 0.001};
        InputParameter<DynamicDOFs> dinp {N};
        Trajectory<DynamicDOFs> dtraj {N};
        finp->duration_discretization = DurationDiscretization::Discrete;
        dinp.duration_discretization = DurationDiscretization::Discrete;
        for (size_t d = 0; d < N; ++d) {
            finp->target_position[d] = 0.05 * static_cast<double>(d + 1);
            finp->max_velocity[d] = 1.5;
            finp->max_acceleration[d] = 3.0;
            finp->max_jerk[d] = 15.0;
            dinp.target_position[d] = finp->target_position[d];
            dinp.max_velocity[d] = 1.5;
            dinp.max_acceleration[d] = 3.0;
            dinp.max_jerk[d] = 15.0;
        }
        REQUIRE( fotg->calculate(*finp, *ftraj) == Result::Working );
        REQUIRE( dotg.calculate(dinp, dtraj) == Result::Working );
        CHECK( ftraj->get_duration() == dtraj.get_duration() );
        std::array<double, N> fp {}, fv {}, fa {};
        std::vector<double> dp(N), dv(N), da(N);
        const double t_mid = 0.5 * ftraj->get_duration();
        ftraj->at_time(t_mid, fp, fv, fa);
        dtraj.at_time(t_mid, dp, dv, da);
        for (size_t d = 0; d < N; ++d) {
            CHECK( fp[d] == dp[d] );
            CHECK( fv[d] == dv[d] );
            CHECK( fa[d] == da[d] );
        }

        // 16-DoF custom container without .size()
        auto notg = std::make_unique<RuckigThrow<N, Phase2NoSizeVec>>(0.001);
        auto ninp = std::make_unique<InputParameter<N, Phase2NoSizeVec>>();
        auto ntraj = std::make_unique<Trajectory<N, Phase2NoSizeVec>>();
        for (size_t d = 0; d < N; ++d) {
            ninp->target_position[d] = 0.05 * static_cast<double>(d + 1);
            ninp->max_velocity[d] = 1.5;
            ninp->max_acceleration[d] = 3.0;
            ninp->max_jerk[d] = 15.0;
        }
        CHECK( notg->calculate(*ninp, *ntraj) == Result::Working );
        CHECK( ntraj->get_duration() > 0.0 );
    }

    SUBCASE("frequency-matrix-discrete-and-tiny-dur") {
        const std::array<double, 11> dts {0.2, 0.1, 1.0/30.0, 1.0/60.0, 1.0/120.0, 1.0/300.0, 1e-3, 5e-4, 2.5e-4, 1.25e-4, 1e-4};
        for (const double dt : dts) {
            Ruckig<4> otg {dt};
            for (const Synchronization sy : {Synchronization::Time, Synchronization::Phase, Synchronization::TimeIfNecessary, Synchronization::None}) {
                InputParameter<4> inp;
                Trajectory<4> traj;
                inp.synchronization = sy;
                inp.duration_discretization = DurationDiscretization::Discrete;
                const std::array<double, 4> rs {1.0, -0.5, 0.25, 0.8};
                for (size_t d = 0; d < 4; ++d) {
                    inp.target_position[d] = rs[d] * 0.2;
                    inp.max_velocity[d] = 2.0;
                    inp.max_acceleration[d] = 5.0;
                    inp.max_jerk[d] = 40.0;
                }
                REQUIRE( otg.calculate(inp, traj) == Result::Working );
                const double dur = traj.get_duration();
                CHECK( std::abs(dur - std::round(dur / dt) * dt) <= 1e-9 * std::max(1.0, dur) );
            }
            // dur < dt and minimum_duration < dt must round up to 1 * dt
            InputParameter<4> tiny;
            Trajectory<4> ttraj;
            tiny.duration_discretization = DurationDiscretization::Discrete;
            tiny.minimum_duration = 0.37 * dt;
            for (size_t d = 0; d < 4; ++d) {
                tiny.target_position[d] = 1e-9;
                tiny.max_velocity[d] = 10.0;
                tiny.max_acceleration[d] = 100.0;
                tiny.max_jerk[d] = 1e5;
            }
            REQUIRE( otg.calculate(tiny, ttraj) == Result::Working );
            CHECK( std::abs(ttraj.get_duration() - dt) <= 1e-12 );
        }
    }

    SUBCASE("high-freq-accumulation-drift-and-output-time-guard") {
        // Uniform-step 4 kHz loop: output.time must match k * dt bit-for-bit (zero drift)
        {
            const double dt = 1.0 / 4000.0;
            Ruckig<1> otg {dt};
            InputParameter<1> inp;
            OutputParameter<1> out;
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {10.0};
            inp.minimum_duration = 10.0;
            inp.duration_discretization = DurationDiscretization::Discrete;
            for (size_t k = 1; k <= 10000; ++k) {
                const Result r = otg.update(inp, out);
                CHECK( r == Result::Working );
                if (k == 1000 || k == 5000 || k == 10000) {
                    CHECK( out.time == static_cast<double>(k) * dt );
                }
                out.pass_to_input(inp);
            }
        }
        // External non-finite output.time guard must return ErrorInvalidInput without poisoning state
        for (const double bad_t : {
                 std::numeric_limits<double>::quiet_NaN(),
                 std::numeric_limits<double>::infinity(),
                 -std::numeric_limits<double>::infinity()
             }) {
            Ruckig<1> otg {0.01};
            InputParameter<1> inp;
            OutputParameter<1> out;
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {5.0};
            REQUIRE( otg.update(inp, out) == Result::Working );
            out.pass_to_input(inp);
            const InputParameter<1> good_inp = inp;
            out.time = bad_t;
            CHECK( otg.update(inp, out) == Result::ErrorInvalidInput );
            // Recovery with finite time must resume cleanly
            out.time = 0.01;
            CHECK( otg.update(good_inp, out) == Result::Working );
            CHECK( std::isfinite(out.new_position[0]) );
        }
    }

    SUBCASE("dynamic-delta-time-switch-and-jitter") {
        // Continuous: jittered dt and 50 Hz <-> 1 kHz switch stay exact
        {
            Ruckig<1> otg {0.001};
            InputParameter<1> inp;
            OutputParameter<1> out;
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {10.0};
            inp.duration_discretization = DurationDiscretization::Continuous;
            double sum_dt {0.0};
            Result r {Result::Working};
            for (size_t k = 0; k < 2000 && r == Result::Working; ++k) {
                const double jitter = (k % 2 == 0) ? 1.2 : 0.8;
                otg.delta_time = ((k >= 50 && k < 70) ? 0.02 : 0.001) * jitter;
                sum_dt += otg.delta_time;
                r = otg.update(inp, out);
                out.pass_to_input(inp);
            }
            CHECK( r == Result::Finished );
            CHECK( std::abs(out.time - sum_dt) <= 1e-12 );
            CHECK( std::abs(out.new_position[0] - 1.0) <= 1e-9 );
        }
        // Discrete: after changing delta_time and calling reset(), duration re-discretizes to new grid
        {
            Ruckig<1> otg {0.001};
            InputParameter<1> inp;
            OutputParameter<1> out;
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {10.0};
            inp.duration_discretization = DurationDiscretization::Discrete;
            REQUIRE( otg.update(inp, out) == Result::Working );
            out.pass_to_input(inp);
            otg.delta_time = 0.02;
            otg.reset();
            REQUIRE( otg.update(inp, out) == Result::Working );
            const double dur = out.trajectory.get_duration();
            CHECK( std::abs(dur - std::round(dur / 0.02) * 0.02) <= 1e-9 * std::max(1.0, dur) );
        }
    }
}


TEST_CASE("industrial-100x-phase1-regressions") {
    SUBCASE("step2-fe-invalid-zero") {
        Ruckig<1> otg;
        InputParameter<1> inp;
        inp.current_position[0] = -2.2063804049300693;
        inp.current_velocity[0] = 1.8295261535636511;
        inp.current_acceleration[0] = -1.0308719860376252;
        inp.target_position[0] = 1.9952923047612592;
        inp.target_velocity[0] = -2.8498241224369534;
        inp.target_acceleration[0] = 3.9611656456947788;
        inp.max_velocity[0] = 4.6971700640075333;
        inp.min_velocity = std::array<double, 1>{-14.594448382843684};
        inp.max_acceleration[0] = 10.737328179414659;
        inp.min_acceleration = std::array<double, 1>{-0.83873453376673601};
        inp.max_jerk[0] = 33.1841201560025;
        inp.minimum_duration = 13.091781978626074;
        Trajectory<1> traj;
        std::feclearexcept(FE_ALL_EXCEPT);
        CHECK( otg.calculate(inp, traj) == Result::Working );
        CHECK( std::fetestexcept(FE_INVALID) == 0 );
        CHECK( traj.get_duration() == doctest::Approx(13.091781978626074).epsilon(1e-12) );

        Profile p;
        p.set_boundary(inp.current_position[0], inp.current_velocity[0], inp.current_acceleration[0],
                       inp.target_position[0], inp.target_velocity[0], inp.target_acceleration[0]);
        p.brake.duration = 0.0;
        p.accel.duration = 0.0;
        std::feclearexcept(FE_ALL_EXCEPT);
        PositionThirdOrderStep2 s2(13.091781978626074,
                                   inp.current_position[0], inp.current_velocity[0], inp.current_acceleration[0],
                                   inp.target_position[0], inp.target_velocity[0], inp.target_acceleration[0],
                                   inp.max_velocity[0], (*inp.min_velocity)[0],
                                   inp.max_acceleration[0], (*inp.min_acceleration)[0], inp.max_jerk[0]);
        (void)s2.get_profile(p);
        CHECK( std::fetestexcept(FE_INVALID) == 0 );

        // 5,000 random 7-DoF solves must trigger zero FE_INVALID exceptions
        constexpr size_t DOFs = 7;
        Ruckig<DOFs> otg7 {0.005};
        std::normal_distribution<double> position_dist {0.0, 4.0};
        std::normal_distribution<double> dynamic_dist {0.0, 0.8};
        std::uniform_real_distribution<double> limit_dist {0.1, 12.0};
        Randomizer<DOFs, decltype(position_dist)> pd {position_dist, 101};
        Randomizer<DOFs, decltype(dynamic_dist)> dd {dynamic_dist, 102};
        Randomizer<DOFs, decltype(limit_dist)> ld {limit_dist, 103};
        InputParameter<DOFs> i7;
        Trajectory<DOFs> t7;
        std::feclearexcept(FE_ALL_EXCEPT);
        size_t solved {0};
        for (size_t k = 0; k < 5000; ++k) {
            pd.fill(i7.current_position);
            dd.fill_or_zero(i7.current_velocity, 0.9);
            dd.fill_or_zero(i7.current_acceleration, 0.8);
            pd.fill(i7.target_position);
            dd.fill_or_zero(i7.target_velocity, 0.7);
            dd.fill_or_zero(i7.target_acceleration, 0.6);
            ld.fill(i7.max_velocity, i7.target_velocity);
            ld.fill(i7.max_acceleration, i7.target_acceleration);
            ld.fill(i7.max_jerk);
            if (!otg7.validate_input<false>(i7)) continue;
            (void)otg7.calculate(i7, t7);
            ++solved;
        }
        CHECK( solved > 4000 );
        CHECK( std::fetestexcept(FE_INVALID) == 0 );
    }

    SUBCASE("wcet-early-exit-and-brake-huge-a0") {
        constexpr size_t N = 32;
        Ruckig<DynamicDOFs> otg {N, 0.001};
        Trajectory<DynamicDOFs> traj {N};
        InputParameter<DynamicDOFs> good {N};
        for (size_t d = 0; d < N; ++d) {
            good.target_position[d] = 0.5;
            good.max_velocity[d] = 2.0;
            good.max_acceleration[d] = 4.0;
            good.max_jerk[d] = 20.0;
        }
        REQUIRE( otg.calculate(good, traj) == Result::Working );
        const double saved_dur = traj.get_duration();

        InputParameter<DynamicDOFs> bad {N};
        std::vector<double> vmin(N), amin(N);
        for (size_t d = 0; d < N; ++d) {
            bad.current_position[d] = -50.03299199454367;
            bad.current_velocity[d] = -2145.153729348829;
            bad.current_acceleration[d] = -2933.3249167822;
            bad.target_position[d] = 53.07987953307551;
            bad.target_velocity[d] = 1063.207231296406;
            bad.target_acceleration[d] = -3655.249389792913;
            bad.max_velocity[d] = 1710.23965756295;
            vmin[d] = -3250.470885931355;
            bad.max_acceleration[d] = 0.005890688246995444;
            amin[d] = -9243.068332467645;
            bad.max_jerk[d] = 1780007.750859698;
        }
        bad.min_velocity = vmin;
        bad.min_acceleration = amin;
        REQUIRE( otg.validate_input<false>(bad) );
        CHECK( otg.calculate(bad, traj) == Result::ErrorTrajectoryDuration );
        CHECK( traj.get_duration() == saved_dur );

        // Subsequent valid solve must match a fresh instance bit-for-bit
        REQUIRE( otg.calculate(good, traj) == Result::Working );
        CHECK( traj.get_duration() == saved_dur );

        // BrakeProfile must not overflow a0^2 for huge a0
        BrakeProfile bp;
        bp.get_position_brake_trajectory(0.0, 1e160, 1e155, -1e155, 1e150, -1e150, 1e150);
        double ps {0.0}, vs {0.0}, as {1e160};
        bp.finalize(ps, vs, as);
        CHECK( std::isfinite(bp.duration) );
        CHECK( bp.v[2] == 0.0 );
        CHECK( bp.a[2] == 0.0 );
    }

    SUBCASE("dirty-axis-cache-bit-exact-and-reset") {
        auto check_parity = [](const auto& hot_traj, const auto& cold_traj) {
            CHECK( hot_traj.get_duration() == cold_traj.get_duration() );
            const auto hp = hot_traj.get_profiles();
            const auto cp = cold_traj.get_profiles();
            REQUIRE( hp.size() == cp.size() );
            for (size_t d = 0; d < hp[0].size(); ++d) {
                CHECK( std::memcmp(&hp[0][d].t, &cp[0][d].t, sizeof(hp[0][d].t)) == 0 );
                CHECK( std::memcmp(&hp[0][d].t_sum, &cp[0][d].t_sum, sizeof(hp[0][d].t_sum)) == 0 );
                CHECK( std::memcmp(&hp[0][d].p, &cp[0][d].p, sizeof(hp[0][d].p)) == 0 );
                CHECK( std::memcmp(&hp[0][d].v, &cp[0][d].v, sizeof(hp[0][d].v)) == 0 );
                CHECK( std::memcmp(&hp[0][d].a, &cp[0][d].a, sizeof(hp[0][d].a)) == 0 );
                CHECK( std::memcmp(&hp[0][d].j, &cp[0][d].j, sizeof(hp[0][d].j)) == 0 );
                CHECK( std::memcmp(&hp[0][d].brake.t, &cp[0][d].brake.t, sizeof(hp[0][d].brake.t)) == 0 );
                CHECK( hp[0][d].brake.duration == cp[0][d].brake.duration );
            }
        };

        // 6-DoF mixed interface & synchronization, Continuous & Discrete
        for (const auto disc : {DurationDiscretization::Continuous, DurationDiscretization::Discrete}) {
            Ruckig<6> hot {0.001};
            InputParameter<6> inp;
            inp.duration_discretization = disc;
            inp.per_dof_control_interface = std::array<ControlInterface, 6>{
                ControlInterface::Position, ControlInterface::Position, ControlInterface::Position,
                ControlInterface::Velocity, ControlInterface::Position, ControlInterface::Position
            };
            inp.per_dof_synchronization = std::array<Synchronization, 6>{
                Synchronization::Time, Synchronization::None, Synchronization::TimeIfNecessary,
                Synchronization::Time, Synchronization::Time, Synchronization::Time
            };
            for (size_t d = 0; d < 6; ++d) {
                inp.current_position[d] = 0.1 * static_cast<double>(d);
                inp.target_position[d] = 0.5 + 0.15 * static_cast<double>(d);
                inp.target_velocity[d] = (d == 3) ? 0.4 : 0.0;
                inp.max_velocity[d] = 2.0;
                inp.max_acceleration[d] = 4.0;
                inp.max_jerk[d] = 20.0;
            }
            Trajectory<6> thot, tcold;
            REQUIRE( hot.calculate(inp, thot) == Result::Working );

            // k=0 repeat (full Step 1 + Step 2 cache hit)
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            { Ruckig<6> cold {0.001}; REQUIRE( cold.calculate(inp, tcold) == Result::Working ); }
            check_parity(thot, tcold);

            // k=1 dirty axis change
            inp.target_position[0] = 1.3;
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            { Ruckig<6> cold {0.001}; REQUIRE( cold.calculate(inp, tcold) == Result::Working ); }
            check_parity(thot, tcold);

            // k=1 sign-of-zero change (-0.0 vs +0.0)
            inp.current_velocity[4] = -0.0;
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            { Ruckig<6> cold {0.001}; REQUIRE( cold.calculate(inp, tcold) == Result::Working ); }
            check_parity(thot, tcold);

            // Change Discrete None axis + reset()
            inp.target_position[1] = 2.1;
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            hot.reset();
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            { Ruckig<6> cold {0.001}; REQUIRE( cold.calculate(inp, tcold) == Result::Working ); }
            check_parity(thot, tcold);
        }

        // In-place Step 2 cache invalidation transitions:
        // Step 2 hit -> new t_profile -> switch limiting_dof -> Phase sync -> failed solve -> repeat
        {
            Ruckig<3> hot {0.001};
            InputParameter<3> inp;
            inp.max_velocity = {2.0, 2.0, 2.0};
            inp.max_acceleration = {4.0, 4.0, 4.0};
            inp.max_jerk = {20.0, 20.0, 20.0};
            inp.target_position = {1.0, 0.4, 0.2};
            inp.synchronization = Synchronization::Time;
            Trajectory<3> thot, tcold;

            auto verify_same = [&](const InputParameter<3>& x) {
                REQUIRE( hot.calculate(x, thot) == Result::Working );
                Ruckig<3> cold {0.001};
                REQUIRE( cold.calculate(x, tcold) == Result::Working );
                check_parity(thot, tcold);
            };

            verify_same(inp); // populate axes 1 & 2 Step 2 cache
            verify_same(inp); // Step 2 hit on axes 1 & 2

            inp.target_position[0] = 1.6; // new t_profile on unchanged axes 1 & 2
            verify_same(inp);

            inp.target_position[2] = 3.0; // switch limiting_dof from 0 to 2 (axis 0 becomes Step 2)
            verify_same(inp);

            inp.synchronization = Synchronization::Phase; // Phase sync overwrites work_profiles
            inp.target_position = {1.0, 0.5, 0.25};
            verify_same(inp);

            // Switch back to Time sync with same geometry (must not reuse stale pre-Phase Step 2 slot)
            inp.synchronization = Synchronization::Time;
            verify_same(inp);

            // Failed solve must leave active trajectory intact and next valid solve bit-exact
            const double ok_dur = thot.get_duration();
            InputParameter<3> bad = inp;
            bad.max_jerk[1] = 0.0;
            CHECK( hot.calculate(bad, thot) == Result::ErrorZeroLimits );
            CHECK( thot.get_duration() == ok_dur );
            verify_same(inp);
        }

        // DynamicDOFs 14-axis dirty-axis parity (k=0, 1, 2)
        {
            constexpr size_t N = 14;
            Ruckig<DynamicDOFs> hot {N, 0.001};
            InputParameter<DynamicDOFs> inp {N};
            for (size_t d = 0; d < N; ++d) {
                inp.target_position[d] = 0.2 + 0.05 * static_cast<double>(d);
                inp.max_velocity[d] = 2.0;
                inp.max_acceleration[d] = 5.0;
                inp.max_jerk[d] = 25.0;
            }
            Trajectory<DynamicDOFs> thot {N}, tcold {N};
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            inp.target_position[3] = 1.7;
            inp.target_position[11] = -0.9;
            REQUIRE( hot.calculate(inp, thot) == Result::Working );
            Ruckig<DynamicDOFs> cold {N, 0.001};
            REQUIRE( cold.calculate(inp, tcold) == Result::Working );
            check_parity(thot, tcold);
        }
    }

    SUBCASE("advance-vs-update-parity-and-nonmonotonic-hint") {
        // 6-DoF Continuous & Discrete
        for (const auto disc : {DurationDiscretization::Continuous, DurationDiscretization::Discrete}) {
            Ruckig<6> r_adv {0.002};
            Ruckig<6> r_upd {0.002};
            InputParameter<6> inp;
            inp.duration_discretization = disc;
            for (size_t d = 0; d < 6; ++d) {
                inp.target_position[d] = 0.3 + 0.12 * static_cast<double>(d);
                inp.max_velocity[d] = 2.0;
                inp.max_acceleration[d] = 5.0;
                inp.max_jerk[d] = 25.0;
            }
            OutputParameter<6> o_adv, o_upd;
            CHECK( r_adv.advance(o_adv) == Result::ErrorInvalidInput );
            REQUIRE( r_adv.update(inp, o_adv) == Result::Working );
            REQUIRE( r_upd.update(inp, o_upd) == Result::Working );
            o_adv.pass_to_input(inp);

            InputParameter<6> inp_upd = inp;
            for (int k = 0; k < 200; ++k) {
                const Result ra = r_adv.advance(o_adv);
                const Result ru = r_upd.update(inp_upd, o_upd);
                CHECK( ra == ru );
                CHECK( o_adv.time == o_upd.time );
                CHECK( o_adv.new_section == o_upd.new_section );
                CHECK( o_adv.did_section_change == o_upd.did_section_change );
                for (size_t d = 0; d < 6; ++d) {
                    CHECK( o_adv.new_position[d] == o_upd.new_position[d] );
                    CHECK( o_adv.new_velocity[d] == o_upd.new_velocity[d] );
                    CHECK( o_adv.new_acceleration[d] == o_upd.new_acceleration[d] );
                }
                o_upd.pass_to_input(inp_upd);
                if (ra != Result::Working) break;
            }

            // Non-monotonic time jump must fall back safely from segment hints
            o_adv.time = 0.05;
            REQUIRE( r_adv.advance(o_adv) == Result::Working );
            std::array<double, 6> ep {}, ev {}, ea {};
            o_adv.trajectory.at_time(o_adv.time, ep, ev, ea);
            for (size_t d = 0; d < 6; ++d) {
                CHECK( o_adv.new_position[d] == ep[d] );
                CHECK( o_adv.new_velocity[d] == ev[d] );
                CHECK( o_adv.new_acceleration[d] == ea[d] );
            }

            r_adv.reset();
            CHECK( r_adv.advance(o_adv) == Result::ErrorInvalidInput );
        }

        // DynamicDOFs advance parity
        {
            constexpr size_t N = 5;
            Ruckig<DynamicDOFs> r_adv {N, 0.005};
            Ruckig<DynamicDOFs> r_upd {N, 0.005};
            InputParameter<DynamicDOFs> inp {N};
            for (size_t d = 0; d < N; ++d) {
                inp.target_position[d] = 0.4 * static_cast<double>(d + 1);
                inp.max_velocity[d] = 2.0;
                inp.max_acceleration[d] = 4.0;
                inp.max_jerk[d] = 20.0;
            }
            OutputParameter<DynamicDOFs> o_adv {N}, o_upd {N};
            REQUIRE( r_adv.update(inp, o_adv) == Result::Working );
            REQUIRE( r_upd.update(inp, o_upd) == Result::Working );
            InputParameter<DynamicDOFs> inp_upd = inp;
            o_upd.pass_to_input(inp_upd);
            for (int k = 0; k < 40; ++k) {
                CHECK( r_adv.advance(o_adv) == r_upd.update(inp_upd, o_upd) );
                CHECK( o_adv.time == o_upd.time );
                for (size_t d = 0; d < N; ++d) {
                    CHECK( o_adv.new_position[d] == o_upd.new_position[d] );
                    CHECK( o_adv.new_velocity[d] == o_upd.new_velocity[d] );
                }
                o_upd.pass_to_input(inp_upd);
            }
        }
    }

    SUBCASE("raw-ptr-at-time-and-unified-at-times") {
        Ruckig<3> otg {0.01};
        InputParameter<3> inp;
        Trajectory<3> traj;
        inp.target_position = {0.5, -0.8, 1.2};
        inp.max_velocity = {2.0, 2.0, 2.0};
        inp.max_acceleration = {4.0, 4.0, 4.0};
        inp.max_jerk = {20.0, 20.0, 20.0};
        REQUIRE( otg.calculate(inp, traj) == Result::Working );

        const double t_q = 0.37 * traj.get_duration();
        std::array<double, 3> vp {}, vv {}, va {};
        traj.at_time(t_q, vp, vv, va);

        constexpr double sentinel = -12345.0;
        std::array<double, 5> rp, rv, ra;
        rp.fill(sentinel); rv.fill(sentinel); ra.fill(sentinel);

        // Null pointer & short length must safely no-op without touching sentinels
        traj.at_time(t_q, nullptr, rv.data(), ra.data(), 3);
        traj.at_time(t_q, rp.data(), nullptr, ra.data(), 3);
        traj.at_time(t_q, rp.data(), rv.data(), nullptr, 3);
        traj.at_time(t_q, rp.data(), rv.data(), ra.data(), 2);
        CHECK( rp[0] == sentinel );
        CHECK( rv[0] == sentinel );
        CHECK( ra[0] == sentinel );

        // Exact length and longer length preserve trailing sentinels and match Vector overload bit-for-bit
        traj.at_time(t_q, rp.data(), rv.data(), ra.data(), 5);
        for (size_t d = 0; d < 3; ++d) {
            CHECK( rp[d] == vp[d] );
            CHECK( rv[d] == vv[d] );
            CHECK( ra[d] == va[d] );
        }
        CHECK( rp[3] == sentinel );
        CHECK( rv[4] == sentinel );

        // Unified std::vector at_times matches at_time bit-for-bit
        const std::vector<double> times {0.0, t_q, traj.get_duration()};
        std::vector<std::array<double, 3>> ps(3), vs(3), as(3);
        traj.at_times(times, ps, vs, as);
        for (size_t i = 0; i < times.size(); ++i) {
            std::array<double, 3> ep {}, ev {}, ea {};
            traj.at_time(times[i], ep, ev, ea);
            CHECK( ps[i] == ep );
            CHECK( vs[i] == ev );
            CHECK( as[i] == ea );
        }
    }
}


TEST_CASE("redteam-hardening-regressions") {
    SUBCASE("bug1-extreme-limits-no-fe-invalid") {
        // Legal huge limits (1e300, 1e160, 1e80) must never trigger FE_INVALID inside Step 1 polynomial formulas
        for (const double lim : {1e80, 1e160, 1e300}) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {1.0};
            inp.max_velocity = {lim};
            inp.max_acceleration = {lim};
            inp.max_jerk = {lim};
            inp.minimum_duration = 100.0;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r == Result::Working );
            if (r == Result::Working) {
                std::array<double, 1> p {}, v {}, a {};
                traj.at_time(traj.get_duration(), p, v, a);
                CHECK( std::isfinite(p[0]) );
                CHECK( std::abs(p[0] - 1.0) <= 1e-6 );
            }
        }
    }

    SUBCASE("bug1-infinite-limits-no-regression") {
        const double inf = std::numeric_limits<double>::infinity();
        const struct { double v; double a; double j; } cases[] = {
            {inf, 2.0, 5.0},
            {2.0, inf, 5.0},
            {inf, inf, 5.0},
        };
        for (const auto& c : cases) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {2.0};
            inp.max_velocity = {c.v};
            inp.max_acceleration = {c.a};
            inp.max_jerk = {c.j};

            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r1 = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r1 == Result::Working );
            if (r1 == Result::Working) {
                const double d1 = traj.get_duration();
                std::array<double, 1> p {}, v {}, a {};
                traj.at_time(d1, p, v, a);
                CHECK( std::isfinite(p[0]) );
                CHECK( std::abs(p[0] - 2.0) <= 1e-6 );

                inp.minimum_duration = d1 + 1.5;
                std::feclearexcept(FE_ALL_EXCEPT);
                const Result r2 = otg.calculate(inp, traj);
                CHECK( std::fetestexcept(FE_INVALID) == 0 );
                CHECK( r2 == Result::Working );
                if (r2 == Result::Working) {
                    CHECK( std::abs(traj.get_duration() - (d1 + 1.5)) <= 1e-6 );
                    traj.at_time(traj.get_duration(), p, v, a);
                    CHECK( std::isfinite(p[0]) );
                    CHECK( std::abs(p[0] - 2.0) <= 1e-6 );
                }
            }
        }
    }

    SUBCASE("bug2-validate-v-at-a-zero-inf-jerk-no-fe-invalid") {
        const double inf = std::numeric_limits<double>::infinity();
        Ruckig<1> otg;
        InputParameter<1> inp;
        inp.current_position = {0.0};
        inp.target_position = {1.0};
        inp.max_velocity = {1.0};
        inp.max_acceleration = {1e165};
        inp.max_jerk = {inf};
        inp.target_acceleration = {-1e160};
        std::feclearexcept(FE_ALL_EXCEPT);
        (void)inp.validate<false>();
        CHECK( std::fetestexcept(FE_INVALID) == 0 );

        inp.target_acceleration = {0.0};
        inp.current_acceleration = {1e160};
        std::feclearexcept(FE_ALL_EXCEPT);
        (void)inp.validate<false>(true, true);
        CHECK( std::fetestexcept(FE_INVALID) == 0 );
        (void)otg;
    }

    SUBCASE("bug3-default-trajectory-deterministic-zero") {
        alignas(Trajectory<6>) unsigned char buf[sizeof(Trajectory<6>)];
        std::memset(buf, 0xFF, sizeof(buf));
        auto* traj = ::new (buf) Trajectory<6>();
        std::array<double, 6> p {}, v {}, a {}, j {};
        size_t sec {99};
        traj->at_time(0.0, p, v, a, j, sec);
        for (size_t d = 0; d < 6; ++d) {
            CHECK( p[d] == 0.0 );
            CHECK( v[d] == 0.0 );
            CHECK( a[d] == 0.0 );
            CHECK( j[d] == 0.0 );
        }
        std::array<Bound, 6> ext {};
        traj->get_position_extrema(ext);
        for (size_t d = 0; d < 6; ++d) {
            CHECK( ext[d].min == 0.0 );
            CHECK( ext[d].max == 0.0 );
            CHECK( ext[d].t_min == 0.0 );
            CHECK( ext[d].t_max == 0.0 );
        }
        traj->~Trajectory<6>();

        Trajectory<DynamicDOFs> dtraj {6};
        std::vector<double> dp(6), dv(6), da(6);
        dtraj.at_time(0.0, dp, dv, da);
        for (size_t d = 0; d < 6; ++d) {
            CHECK( dp[d] == 0.0 );
            CHECK( dv[d] == 0.0 );
            CHECK( da[d] == 0.0 );
        }
    }

    SUBCASE("bug4-inf-time-and-step-output-overflow") {
        Ruckig<1> otg {0.01};
        InputParameter<1> inp;
        OutputParameter<1> out;
        inp.target_position = {1.0};
        inp.max_velocity = {2.0};
        inp.max_acceleration = {4.0};
        inp.max_jerk = {20.0};
        REQUIRE( otg.update(inp, out) == Result::Working );

        for (const double inf_t : {std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()}) {
            std::array<double, 1> p {}, v {}, a {};
            std::feclearexcept(FE_ALL_EXCEPT);
            out.trajectory.at_time(inf_t, p, v, a);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( std::isnan(p[0]) );
            CHECK( std::isnan(v[0]) );
            CHECK( std::isnan(a[0]) );
        }

        // step_output overflow must return ErrorInvalidInput without corrupting output
        otg.delta_time = 1e308;
        out.time = 1e308;
        const double saved_p = out.new_position[0];
        std::feclearexcept(FE_ALL_EXCEPT);
        const Result r = otg.advance(out);
        CHECK( r == Result::ErrorInvalidInput );
        CHECK( std::fetestexcept(FE_INVALID) == 0 );
        CHECK( out.time == 1e308 );
        CHECK( out.new_position[0] == saved_p );
    }

    SUBCASE("bug5-early-error-clears-calculation-duration") {
        Ruckig<2> otg {0.005};
        InputParameter<2> inp;
        OutputParameter<2> out;
        out.calculation_duration = 123.456;
        CHECK( otg.advance(out) == Result::ErrorInvalidInput );
        CHECK( out.calculation_duration == 0.0 );

        InputParameter<2> bad;
        bad.max_velocity = {std::numeric_limits<double>::quiet_NaN(), 1.0};
        out.calculation_duration = 654.321;
        CHECK( otg.update(bad, out) == Result::ErrorInvalidInput );
        CHECK( out.calculation_duration == 0.0 );
    }

    SUBCASE("pass-to-input-and-input-metadata-fixes") {
        OutputParameter<DynamicDOFs> out {6};
        InputParameter<DynamicDOFs> short_inp {3};
        out.pass_to_input(short_inp);
        CHECK( short_inp.degrees_of_freedom == 3 );
        CHECK( short_inp.current_position.size() == 3 );

        InputParameter<2> inp;
        inp.synchronization = Synchronization::None;
        CHECK( inp.to_string().find("Synchronization::None") != std::string::npos );
        CHECK( inp.to_string().find("Synchronization.No") == std::string::npos );
        inp.synchronization = Synchronization::TimeIfNecessary;
        CHECK( inp.to_string().find("Synchronization::TimeIfNecessary") != std::string::npos );

        InputParameter<2> inp2 = inp;
        inp2.interrupt_calculation_duration = 500.0;
        CHECK( inp != inp2 );
    }
}


TEST_CASE("industrial-10-agent-hardening") {
    const double inf = std::numeric_limits<double>::infinity();

    SUBCASE("P1-1-time-acc0-two-step-sqrt-guard") {
        auto run_case = [](double p0, double v0, double a0, double pf, double vf, double af,
                           double vMin, double vMax, double aMin, double aMax, double jMax) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {p0};
            inp.current_velocity = {v0};
            inp.current_acceleration = {a0};
            inp.target_position = {pf};
            inp.target_velocity = {vf};
            inp.target_acceleration = {af};
            inp.min_velocity = std::array<double, 1>{vMin};
            inp.max_velocity = {vMax};
            inp.min_acceleration = std::array<double, 1>{aMin};
            inp.max_acceleration = {aMax};
            inp.max_jerk = {jMax};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                std::array<double, 1> p {}, v {}, a {};
                traj.at_time(traj.get_duration(), p, v, a);
                CHECK( std::isfinite(p[0]) );
                CHECK( std::isfinite(v[0]) );
                CHECK( std::isfinite(a[0]) );
            }
        };

        run_case(0.0, 0.0, 10.0, 0.0, 0.0, 0.0, -2.0, 2.0, -100.0, 1e-9, 100.0);
        run_case(0.0, 0.0, -10.0, 0.0, 0.0, 0.0, -2.0, 2.0, -1e-9, 100.0, 100.0);
        run_case(0.0, 1.0, 1e-12, 0.0, 0.0, 0.0, -1.0, 1.0, -1e-12, 1e-12, 1.0);
        run_case(0.0, 846.675, 0.26, 5000.0, 846.675, 0.0, -896.26, 896.26, -0.00616, 0.3027, 0.28);

        // Direct step1 check for time_acc0_two_step discriminant guard
        PositionThirdOrderStep1 s1 {0.0, 1.0, 1e-12, 0.0, 0.0, 0.0, 1.0, -1.0, 1e-12, -1e-12, 1.0};
        Profile p_in;
        p_in.set_boundary(0.0, 1.0, 1e-12, 0.0, 0.0, 0.0);
        Block blk;
        std::feclearexcept(FE_ALL_EXCEPT);
        (void)s1.get_profile(p_in, blk);
        CHECK( std::fetestexcept(FE_INVALID) == 0 );
    }

    SUBCASE("P1-3-product-denominator-underflow") {
        // Position: A=[-2, 1e160], J=1e160 and J=1e300
        for (const auto& c : std::array<std::pair<double, double>, 2>{{{1e160, 1e160}, {2.0, 1e300}}}) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.target_position = {2.0};
            inp.min_velocity = std::array<double, 1>{-2.0};
            inp.max_velocity = {2.0};
            inp.min_acceleration = std::array<double, 1>{-2.0};
            inp.max_acceleration = {c.first};
            inp.max_jerk = {c.second};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
        // Velocity: J=1e300 and A=[-2, 1e160], J=5, md=10
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.target_velocity = {2.0};
            inp.min_acceleration = std::array<double, 1>{-2.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {1e300};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.target_velocity = {2.0};
            inp.min_acceleration = std::array<double, 1>{-2.0};
            inp.max_acceleration = {1e160};
            inp.max_jerk = {5.0};
            inp.minimum_duration = 10.0;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
    }

    SUBCASE("P1-4-no-quiet-nan-in-std-max") {
        for (const double j : {1e28, 1e50}) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_acceleration = {1e28};
            inp.target_position = {1.0};
            inp.min_velocity = std::array<double, 1>{-2.0};
            inp.max_velocity = {2.0};
            inp.min_acceleration = std::array<double, 1>{-2.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {j};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                std::array<double, 1> p {}, v {}, a {};
                traj.at_time(traj.get_duration(), p, v, a);
                CHECK( std::isfinite(p[0]) );
            }
        }
    }

    SUBCASE("P1-5-second-order-and-velocity-inf-guards") {
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.target_position = {2.0};
            inp.min_velocity = std::array<double, 1>{-1e160};
            inp.max_velocity = {1e160};
            inp.min_acceleration = std::array<double, 1>{-1e160};
            inp.max_acceleration = {1e160};
            inp.max_jerk = {inf};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {1.0};
            inp.target_position = {-2.0};
            inp.target_velocity = {0.0};
            inp.max_velocity = {1e308};
            inp.min_velocity = std::array<double, 1>{-1e308};
            inp.max_acceleration = {1e308};
            inp.min_acceleration = std::array<double, 1>{-1.0};
            inp.max_jerk = {inf};
            inp.minimum_duration = 0.5;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.target_velocity = {1.0};
            inp.max_acceleration = {1e200};
            inp.min_acceleration = std::array<double, 1>{-1e200};
            inp.max_jerk = {1e200};
            inp.minimum_duration = 1.0;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
    }

    SUBCASE("P1-6-brake-extreme-scales-and-nan-proof-duration") {
        {
            BrakeProfile bp;
            double ps {0.0}, vs {2e-200}, as {0.0};
            std::feclearexcept(FE_ALL_EXCEPT);
            bp.get_position_brake_trajectory(vs, as, 1e-200, -1e-200, 1e-200, -1e-200, 1.0);
            bp.finalize(ps, vs, as);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( bp.t[1] > 0.0 );
            CHECK( std::abs(vs) <= 1e-200 + 1e-212 );
        }
        {
            BrakeProfile bp;
            double ps {0.0}, vs {1e200}, as {0.0};
            std::feclearexcept(FE_ALL_EXCEPT);
            bp.get_position_brake_trajectory(vs, as, 1e199, -1e199, 1e201, -1e201, 1e200);
            bp.finalize(ps, vs, as);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( std::isfinite(ps) );
            CHECK( std::isfinite(vs) );
            CHECK( std::isfinite(as) );
        }
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_acceleration = {1e200};
            inp.target_position = {1.0};
            inp.max_velocity = {2.0};
            inp.max_acceleration = {2.0};
            inp.max_jerk = {1e50};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r == Result::ErrorTrajectoryDuration );
        }
    }

    SUBCASE("P1-7-step2-tf-guard-asymmetric-and-infinite-cruise") {
        // Huge minimum_duration must not trigger dt1 - dt2 inf-inf NaN
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_acceleration = {0.1};
            inp.target_position = {1.0};
            inp.max_velocity = {1.0};
            inp.max_acceleration = {1.0};
            inp.max_jerk = {1.0};
            inp.minimum_duration = 1e55;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r != Result::Working );
        }
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_acceleration = {0.1};
            inp.target_position = {1.0};
            inp.max_velocity = {1e28};
            inp.max_acceleration = {1e28};
            inp.max_jerk = {1e28};
            inp.minimum_duration = 1e25;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r != Result::Working );
        }
        // Asymmetric huge finite limits (both sides finite per validate contract)
        for (const double pf : {1.0, -2.0}) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.target_position = {pf};
            inp.min_velocity = std::array<double, 1>{-2.0};
            inp.max_velocity = {1e50};
            inp.min_acceleration = std::array<double, 1>{-5.0};
            inp.max_acceleration = {1e50};
            inp.max_jerk = {10.0};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r == Result::Working );
            if (r == Result::Working) {
                std::array<double, 1> p {}, v {}, a {};
                traj.at_time(traj.get_duration(), p, v, a);
                CHECK( std::abs(p[0] - pf) <= 1e-6 );
            }
        }
        // Infinite velocity or acceleration with huge finite counterpart across 1e33->2e33 cliff
        for (const double lim : {1e30, 1e33, 2e33, 1e50, 1e100, 1e300}) {
            for (const bool inf_v : {true, false}) {
                Ruckig<1> otg;
                InputParameter<1> inp;
                Trajectory<1> traj;
                inp.target_position = {1.0};
                inp.min_velocity = std::array<double, 1>{inf_v ? -inf : -lim};
                inp.max_velocity = {inf_v ? inf : lim};
                inp.min_acceleration = std::array<double, 1>{inf_v ? -lim : -inf};
                inp.max_acceleration = {inf_v ? lim : inf};
                inp.max_jerk = {lim};
                inp.minimum_duration = 10.0;
                std::feclearexcept(FE_ALL_EXCEPT);
                const Result r = otg.calculate(inp, traj);
                CHECK( std::fetestexcept(FE_INVALID) == 0 );
                CHECK( r == Result::Working );
                if (r == Result::Working) {
                    CHECK( std::abs(traj.get_duration() - 10.0) <= 1e-6 );
                    std::array<double, 1> p {}, v {}, a {};
                    traj.at_time(traj.get_duration(), p, v, a);
                    CHECK( std::abs(p[0] - 1.0) <= 1e-6 );
                }
            }
        }
        // Regression for {inf,2,5}, {2,inf,5}, {inf,inf,5}
        const struct { double v; double a; double j; } inf_cases[] = {
            {inf, 2.0, 5.0},
            {2.0, inf, 5.0},
            {inf, inf, 5.0},
        };
        for (const auto& c : inf_cases) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.target_position = {2.0};
            inp.max_velocity = {c.v};
            inp.max_acceleration = {c.a};
            inp.max_jerk = {c.j};
            std::feclearexcept(FE_ALL_EXCEPT);
            CHECK( otg.calculate(inp, traj) == Result::Working );
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
        }
    }

    SUBCASE("P1-8-asymmetric-zero-accel-second-order") {
        for (const double v0 : {1e-12, 1e-16}) {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_velocity = {v0};
            inp.target_position = {100.0};
            inp.target_velocity = {1.0};
            inp.max_velocity = {10.0};
            inp.min_velocity = std::array<double, 1>{-10.0};
            inp.max_acceleration = {1.0};
            inp.min_acceleration = std::array<double, 1>{0.0};
            inp.max_jerk = {inf};
            inp.minimum_duration = 200.0;
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            CHECK( r == Result::Working );
            if (r == Result::Working) {
                CHECK( std::abs(traj.get_duration() - 200.0) <= 1e-6 );
            }
        }
    }

    SUBCASE("P1-9-extrema-and-first-time-huge-scale") {
        Ruckig<1> otg;
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_position = {0.0};
        inp.current_acceleration = {1e160};
        inp.target_position = {1e160};
        inp.max_velocity = {1e160};
        inp.max_acceleration = {1e160};
        inp.max_jerk = {1e160};
        std::feclearexcept(FE_ALL_EXCEPT);
        const Result r = otg.calculate(inp, traj);
        CHECK( std::fetestexcept(FE_INVALID) == 0 );
        if (r == Result::Working) {
            std::array<Bound, 1> ext {};
            std::feclearexcept(FE_ALL_EXCEPT);
            traj.get_position_extrema(ext);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            std::feclearexcept(FE_ALL_EXCEPT);
            (void)traj.get_first_time_at_position(0, 0.5e160);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
        }
    }

    SUBCASE("P1-10-strictly-zero-limited-scaling") {
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.current_position = {0.0};
            inp.current_velocity = {0.0};
            inp.target_position = {1e-6};
            inp.target_velocity = {2e-16};
            inp.max_velocity = {1.0};
            inp.min_velocity = std::array<double, 1>{-1.0};
            inp.max_acceleration = {1.0};
            inp.min_acceleration = std::array<double, 1>{0.0};
            inp.max_jerk = {inf};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
        {
            Ruckig<1> otg;
            InputParameter<1> inp;
            Trajectory<1> traj;
            inp.control_interface = ControlInterface::Velocity;
            inp.current_acceleration = {0.5e-4};
            inp.target_acceleration = {0.5e-4};
            inp.target_velocity = {1e-17};
            inp.max_acceleration = {1e5};
            inp.min_acceleration = std::array<double, 1>{0.0};
            inp.max_jerk = {1e8};
            std::feclearexcept(FE_ALL_EXCEPT);
            const Result r = otg.calculate(inp, traj);
            CHECK( std::fetestexcept(FE_INVALID) == 0 );
            if (r == Result::Working) {
                CHECK( std::isfinite(traj.get_duration()) );
            }
        }
    }

    SUBCASE("P2-1-stale-brake-slots-cleared") {
        Ruckig<1> otg;
        InputParameter<1> inp;
        Trajectory<1> traj;
        inp.current_velocity = {5.0};
        inp.target_position = {0.0};
        inp.min_velocity = std::array<double, 1>{-2.0};
        inp.max_velocity = {2.0};
        inp.min_acceleration = std::array<double, 1>{-4.0};
        inp.max_acceleration = {4.0};
        inp.max_jerk = {20.0};
        REQUIRE( otg.calculate(inp, traj) == Result::Working );
        REQUIRE( traj.get_profiles()[0][0].brake.duration > 0.0 );

        inp.current_velocity = {0.0};
        inp.target_position = {1.0};
        REQUIRE( otg.calculate(inp, traj) == Result::Working );
        const auto profs = traj.get_profiles();
        const auto& br = profs[0][0].brake;
        CHECK( br.duration == 0.0 );
        for (size_t i = 0; i < 2; ++i) {
            CHECK( br.t[i] == 0.0 );
            CHECK( br.j[i] == 0.0 );
            CHECK( br.a[i] == 0.0 );
            CHECK( br.v[i] == 0.0 );
            CHECK( br.p[i] == 0.0 );
        }
        const auto& ac = profs[0][0].accel;
        CHECK( ac.duration == 0.0 );
        for (size_t i = 0; i < 2; ++i) {
            CHECK( ac.t[i] == 0.0 );
            CHECK( ac.j[i] == 0.0 );
            CHECK( ac.a[i] == 0.0 );
            CHECK( ac.v[i] == 0.0 );
            CHECK( ac.p[i] == 0.0 );
        }
    }

    SUBCASE("P2-2-input-parameter-operator-eq") {
        InputParameter<2> a;
        InputParameter<2> b;
        CHECK( a == b );
        CHECK_FALSE( a != b );

        b.target_position[1] = 1.0;
        CHECK_FALSE( a == b );
        CHECK( a != b );

        b = a;
        b.minimum_duration = 2.5;
        CHECK_FALSE( a == b );

        b = a;
        b.interrupt_calculation_duration = 100.0;
        CHECK_FALSE( a == b );
    }

    SUBCASE("double-blocked-5-profile-sync-regression") {
        auto make_prof = [](double dur, Profile::Direction dir) {
            Profile p {};
            p.t_sum = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, dur};
            p.brake.duration = 0.0;
            p.accel.duration = 0.0;
            p.direction = dir;
            return p;
        };
        std::array<Profile, 10> vp;
        vp[0] = make_prof(1.0, Profile::Direction::UP);
        vp[1] = make_prof(2.0, Profile::Direction::UP);
        vp[2] = make_prof(3.0, Profile::Direction::UP);
        vp[3] = make_prof(4.0, Profile::Direction::DOWN);
        vp[4] = make_prof(5.0, Profile::Direction::DOWN);
        Block blk;
        REQUIRE( Block::calculate_block(blk, vp, 5) );
        REQUIRE( blk.a.has_value() );
        REQUIRE( blk.b.has_value() );
        CHECK( blk.a->left == doctest::Approx(2.0) );
        CHECK( blk.a->right == doctest::Approx(3.0) );
        CHECK( blk.b->left == doctest::Approx(4.0) );
        CHECK( blk.b->right == doctest::Approx(5.0) );
        CHECK( blk.is_blocked(2.5) );
        CHECK_FALSE( blk.is_blocked(3.5) );
        CHECK( blk.is_blocked(4.5) );
        CHECK_FALSE( blk.is_blocked(5.5) );
        CHECK_FALSE( blk.get_profile(inf).t_sum.back() < 0.0 );
    }
}


int main(int argc, char** argv) {
    doctest::Context context;

    if (argc > 1 && std::isdigit(argv[1][0])) {
        number_trajectories = std::stol(argv[1]);
    }
    if (argc > 2 && std::isdigit(argv[2][0])) {
        seed = std::stoi(argv[2]);
    }

    context.applyCommandLine(argc, argv);

    position_second_random_3 = std::min<size_t>(250000, number_trajectories / 25);
    random_direction_3 = std::min<size_t>(250000, number_trajectories / 50);
    random_discrete_3 = std::min<size_t>(250000, number_trajectories / 10);
    velocity_random_3 = number_trajectories / 10;
    velocity_random_discrete_3 = std::min<size_t>(250000, number_trajectories / 10);
    velocity_second_random_3 = std::min<size_t>(250000, number_trajectories / 25);

    const size_t remainder = number_trajectories - (random_direction_3 + velocity_random_3 + random_discrete_3 + position_second_random_3 + velocity_second_random_3); // 1. Normal, 2. High
    position_random_3 = (size_t)(remainder * 95/100);
    random_3_high = (size_t)(remainder * 5/100);

    std::cout << "<number_trajectories>" << std::endl;
    std::cout << "\tPosition (3 DoF): " << position_random_3 << std::endl;
    std::cout << "\tPosition Discrete (3 DoF): " << random_discrete_3 << std::endl;
    std::cout << "\tPosition High Limits (3 DoF): " << random_3_high << std::endl;
    std::cout << "\tPosition Second Order (3 DoF): " << position_second_random_3 << std::endl;
    std::cout << "\tVelocity (3 DoF): " << velocity_random_3 << std::endl;
    std::cout << "\tVelocity Discrete (3 DoF): " << velocity_random_discrete_3 << std::endl;
    std::cout << "\tVelocity Second Order (3 DoF): " << velocity_second_random_3 << std::endl;
    std::cout << "Total: " << number_trajectories << std::endl;

    return context.run();
}
