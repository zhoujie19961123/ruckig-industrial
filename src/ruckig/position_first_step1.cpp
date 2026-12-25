#include <cmath>
#include <limits>

#include <ruckig/block.hpp>
#include <ruckig/position.hpp>


namespace ruckig {

PositionFirstOrderStep1::PositionFirstOrderStep1(double p0, double pf, double vMax, double vMin): _vMax(vMax), _vMin(vMin) {
    pd = pf - p0;
}

bool PositionFirstOrderStep1::get_profile(const Profile& input, Block& block) {
    auto& p = block.p_min;
    p.set_boundary(input);

    p.t[0] = 0;
    p.t[1] = 0;
    p.t[2] = 0;
    p.t[4] = 0;
    p.t[5] = 0;
    p.t[6] = 0;

    double vf = (pd > 0) ? _vMax : _vMin;
    if (std::abs(pd) < std::numeric_limits<double>::epsilon()) {
        p.t[3] = 0.0;
        vf = 0.0;
    } else if (vf == 0.0) {
        return false;
    } else {
        p.t[3] = pd / vf;
    }

    if (p.check_for_first_order<Profile::ControlSigns::UDDU, Profile::ReachedLimits::VEL>(vf)) {
        block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
        block.a = std::nullopt;
        block.b = std::nullopt;
        return true;
    }
    return false;
}

} // namespace ruckig
