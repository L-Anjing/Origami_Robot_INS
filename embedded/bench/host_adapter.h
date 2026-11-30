#pragma once
#include "reduced_filter.h"
#include "static_calibration.h"
namespace origami::embedded
{
template <class T, int Count = 6>
Parameters<T, Count> host_parameters(const Json &c, const Model &model, const Calibration &cal)
{
    Parameters<T, Count> p;
    if (c.value("root_ahrs_feedback", false))
        throw std::invalid_argument("Fixed-memory baseline supports gyro-only propagation; AHRS "
                                    "feedback Jacobians are not implemented");
    p.gravity = T(c.at("gravity_m_s2").get<double>());
    p.position_gate = T(c.at("joint_filter").at("position_nis_limit").get<double>());
    p.axis_gate = T(c.at("joint_filter").at("axis_nis_limit").get<double>());
    if (c.at("noise").value("common_bias_correlation", 0.) != 0.)
        throw std::invalid_argument(
            "Fixed-memory baseline currently requires independent sensor bias noise");
    auto stds = c["robot"]["eskf"]["initial_std"];
    p.prior_std = {T(stds["position_m"].get<double>()), T(stds["velocity_m_s"].get<double>()),
                   T(stds["attitude_deg"].get<double>() * origami::pi / 180),
                   T(stds["gyro_bias_rad_s"].get<double>()),
                   T(stds["accel_bias_m_s2"].get<double>())};
    auto d = c["robot"]["eskf"]["noise_density"];
    p.density = {T(d["gyro_rad_s_sqrt_hz"].get<double>()), T(d["accel_m_s2_sqrt_hz"].get<double>()),
                 T(d["gyro_bias_random_walk"].get<double>()),
                 T(d["accel_bias_random_walk"].get<double>())};
    p.root.p = vector3(c["robot"]["initial_root_W_m"]).cast<T>();
    p.root.v = vector3(c["initial_velocity_m_s"]).cast<T>();
    auto q = c["initial_root_quaternion_wxyz"];
    p.root.q = Quat<T>(T(q[0].get<double>()), T(q[1].get<double>()), T(q[2].get<double>()),
                       T(q[3].get<double>()));
    for (int i = 0; i < Count; ++i)
    {
        p.bg[i] = cal.gyro[i].cast<T>();
        p.ba[i] = cal.accel[i].cast<T>();
    }
    for (int j = 0; j < Count - 1; ++j)
    {
        p.joints[j].parent_point = (model.joints[j].translation +
                                    model.joints[j].rest_rotation * model.joints[j].anchor_child)
                                       .cast<T>();
        p.joints[j].child_point = model.joints[j].anchor_child.cast<T>();
        p.joints[j].axis = model.joints[j].axis_child.cast<T>();
        p.joints[j].rest = model.joints[j].rest_rotation.cast<T>();
        p.joints[j].reference = T(model.joints[j].reference);
        p.theta[j] = T(c["initial_joint_angles_rad"][j].get<double>());
        p.nu[j] = T(c["initial_joint_rates_rad_s"][j].get<double>());
    }
    p.root.bg = p.bg[0];
    p.root.ba = p.ba[0];
    p.dt = T(1 / c["sample_rate_hz"].get<double>());
    p.position_sigma = T(c["joint_filter"]["position_std_m"].get<double>());
    p.axis_sigma = T(c["joint_filter"]["axis_std_rad"].get<double>());
    auto quality = c["robot"]["quality"];
    p.impact_g = T(quality["impact_force_norm_g"].get<double>());
    p.accel_range_g = T(quality["accelerometer_range_g"].get<double>());
    p.gyro_range = T(quality["gyroscope_range_deg_s"].get<double>() * origami::pi / 180);
    p.impact_multiplier = T(quality["impact_noise_multiplier"].get<double>());
    return p;
}
} // namespace origami::embedded
