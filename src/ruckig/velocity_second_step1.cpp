#include <cmath>
#include <limits>

#include <ruckig/block.hpp>
#include <ruckig/velocity.hpp>


namespace ruckig {

VelocitySecondOrderStep1::VelocitySecondOrderStep1(double v0, double vf, double aMax, double aMin): _aMax(aMax), _aMin(aMin) {
    vd = vf - v0;
}

bool VelocitySecondOrderStep1::get_profile(const Profile& input, Block& block) {
    auto& p = block.p_min;
    p.set_boundary(input);

    p.t[0] = 0;
    p.t[2] = 0;
    p.t[3] = 0;
    p.t[4] = 0;
    p.t[5] = 0;
    p.t[6] = 0;

    double af = (vd > 0) ? _aMax : _aMin;
    if (std::abs(vd) < std::numeric_limits<double>::epsilon()) {
        p.t[1] = 0.0;
        af = 0.0;
    } else if (af == 0.0) {
        return false;
    } else {
        p.t[1] = vd / af;
    }

    if (p.check_for_second_order_velocity<Profile::ControlSigns::UDDU, Profile::ReachedLimits::ACC0>(af)) {
        p.pf = p.p.back();
        block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
        block.a = std::nullopt;
        block.b = std::nullopt;
        return true;
    }
    return false;
}

} // namespace ruckig
