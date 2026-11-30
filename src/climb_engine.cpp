#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

inline double clamp_value(const double x, const double lower, const double upper) {
  return std::max(lower, std::min(upper, x));
}

std::vector<double> make_storm_dt(const double hours) {
  const int full_hours = static_cast<int>(std::floor(hours));
  const double remainder = hours - full_hours;
  std::vector<double> dt;
  if (full_hours > 0) dt.assign(full_hours, 1.0);
  if (remainder > 1e-8) dt.push_back(remainder);
  return dt;
}

std::vector<double> make_dry_dt(const double hours, const double maximum_step = 4.0) {
  std::vector<double> dt;
  if (!std::isfinite(hours) || hours <= 1e-8) return dt;
  const int full_steps = static_cast<int>(std::floor(hours / maximum_step));
  const double remainder = hours - full_steps * maximum_step;
  if (full_steps > 0) dt.assign(full_steps, maximum_step);
  if (remainder > 1e-8) dt.push_back(remainder);
  return dt;
}

void route_subsurface_step(
    double storage[4], double flux[4], const double dt_hr,
    const double subsurface_depth[4], const double minimum_storage[4],
    const double maximum_storage[4], const double smwt_ss,
    const double wetness_denominator, const double kd_ss_hourly,
    const double b_ss) {
  for (int i = 0; i < 4; ++i) {
    const double sm_i = storage[i] / subsurface_depth[i];
    const double relative_wetness = clamp_value(
      (sm_i - smwt_ss) / wetness_denominator, 0.0, 1.0
    );
    const double drainage_potential =
      kd_ss_hourly * dt_hr * std::pow(relative_wetness, b_ss);
    const double donor_available = std::max(0.0, storage[i] - minimum_storage[i]);
    if (i < 3) {
      const double receiver_room = std::max(0.0, maximum_storage[i + 1] - storage[i + 1]);
      flux[i] = std::min(drainage_potential, std::min(donor_available, receiver_room));
      storage[i] -= flux[i];
      storage[i + 1] += flux[i];
    } else {
      flux[i] = std::min(drainage_potential, donor_available);
      storage[i] -= flux[i];
    }
  }
}

} // namespace

// [[Rcpp::export]]
DataFrame climb_model_cpp_engine(
    NumericVector par, const double initial_condition,
    NumericVector precipitation, NumericVector pet,
    NumericVector epsilon, NumericVector rh_fraction) {
  if (par.size() != 13) stop("`par` must contain exactly 13 parameters.");
  const R_xlen_t n = precipitation.size();
  if (pet.size() != n || epsilon.size() != n || rh_fraction.size() != n) {
    stop("Precomputed forcing vectors must have identical lengths.");
  }
  if (n < 1) stop("Precomputed forcing must contain at least one day.");

  const double smtd_ss = par[0], smwt_ss = par[1], mr = par[2];
  const double smcap_s = par[3], smcap_ss = par[4];
  const double b_s = par[5], b_ss = par[6], kd_s = par[7], kd_ss = par[8];
  const double smwt_s = par[9], smtd_s = par[10], q_value = par[11], dstorm = par[12];

  const double layer_depth[5] = {50.0, 50.0, 100.0, 300.0, 500.0};
  const double subsurface_depth[4] = {50.0, 100.0, 300.0, 500.0};
  const double omega[5] = {5.0 / 15.0, 4.0 / 15.0, 3.0 / 15.0, 2.0 / 15.0, 1.0 / 15.0};
  double wacp_default[5], wacp_default_sum = 0.0;
  for (int i = 0; i < 5; ++i) {
    wacp_default[i] = layer_depth[i] * omega[i];
    wacp_default_sum += wacp_default[i];
  }
  for (int i = 0; i < 5; ++i) wacp_default[i] /= wacp_default_sum;

  const double smtd_layer[5] = {smtd_s, smtd_ss, smtd_ss, smtd_ss, smtd_ss};
  const double smcap_layer[5] = {smcap_s, smcap_ss, smcap_ss, smcap_ss, smcap_ss};
  double minimum_storage[5], maximum_storage[5];
  for (int i = 0; i < 5; ++i) {
    minimum_storage[i] = smtd_layer[i] * layer_depth[i];
    maximum_storage[i] = smcap_layer[i] * layer_depth[i];
  }
  double minimum_subsurface_storage[4], maximum_subsurface_storage[4];
  for (int i = 0; i < 4; ++i) {
    minimum_subsurface_storage[i] = smwt_ss * subsurface_depth[i];
    maximum_subsurface_storage[i] = smcap_ss * subsurface_depth[i];
  }

  const double surface_threshold_storage = smwt_s * 50.0;
  const double surface_wetness_denominator = std::max(1e-6, smcap_s - smwt_s);
  const double subsurface_wetness_denominator = std::max(1e-6, smcap_ss - smwt_ss);
  const double kd_s_hourly_storm = kd_s / std::max(dstorm, 1.0);
  const double kd_s_hourly_dry = kd_s / 24.0;
  const double kd_ss_hourly = kd_ss / 24.0;
  const std::vector<double> storm_dt = make_storm_dt(dstorm);
  const std::vector<double> remaining_dt = make_dry_dt(24.0 - dstorm);
  const std::vector<double> dry_day_dt = make_dry_dt(24.0);

  NumericVector SMacp(n, NA_REAL), SMp(n, NA_REAL), SMs(n, NA_REAL);
  NumericVector SM2(n, NA_REAL), SM3(n, NA_REAL), SM4(n, NA_REAL), SM5(n, NA_REAL);
  NumericVector CL(n, NA_REAL), CL_s(n, NA_REAL), CL_ss(n, NA_REAL);
  NumericVector ET(n, NA_REAL), PET(n, NA_REAL), Q(n, NA_REAL), I(n, NA_REAL), P_minus_Q(n, NA_REAL);
  NumericVector D2(n, NA_REAL), D3(n, NA_REAL), D4(n, NA_REAL), L(n, NA_REAL);
  NumericVector ET1(n, NA_REAL), ET2(n, NA_REAL), ET3(n, NA_REAL), ET4(n, NA_REAL), ET5(n, NA_REAL);
  NumericVector Wacp_1(n, NA_REAL), Wacp_2(n, NA_REAL), Wacp_3(n, NA_REAL), Wacp_4(n, NA_REAL), Wacp_5(n, NA_REAL);
  NumericVector WET_1(n, NA_REAL), WET_2(n, NA_REAL), WET_3(n, NA_REAL), WET_4(n, NA_REAL), WET_5(n, NA_REAL);
  NumericVector q_output(n, q_value);

  SMs[0] = std::min(smcap_s, std::max(smtd_s, initial_condition));
  SMp[0] = SMs[0];
  SMacp[0] = SMs[0];
  double sm_ss_init = (SMp[0] * 1000.0 - SMs[0] * 50.0) / 950.0;
  sm_ss_init = std::min(smcap_ss, std::max(smtd_ss, sm_ss_init));
  SM2[0] = SM3[0] = SM4[0] = SM5[0] = sm_ss_init;
  Wacp_1[0] = wacp_default[0]; Wacp_2[0] = wacp_default[1];
  Wacp_3[0] = wacp_default[2]; Wacp_4[0] = wacp_default[3]; Wacp_5[0] = wacp_default[4];

  for (R_xlen_t t = 1; t < n; ++t) {
    const double previous_sm[5] = {SMs[t - 1], SM2[t - 1], SM3[t - 1], SM4[t - 1], SM5[t - 1]};
    double surface_storage = previous_sm[0] * layer_depth[0];
    double subsurface_storage[4];
    for (int i = 0; i < 4; ++i) subsurface_storage[i] = previous_sm[i + 1] * subsurface_depth[i];
    double daily_drainage[4] = {0.0, 0.0, 0.0, 0.0};
    Q[t] = 0.0; I[t] = 0.0; P_minus_Q[t] = 0.0;
    const bool rain_today = std::isfinite(precipitation[t]) && precipitation[t] > 0.0;

    if (rain_today) {
      const double rain_intensity = precipitation[t] / dstorm;
      for (const double dt_hr : storm_dt) {
        surface_storage += rain_intensity * dt_hr;
        const double sm_surface = std::min(smcap_s, surface_storage / 50.0);
        const double layer2_room = std::max(0.0, maximum_subsurface_storage[0] - subsurface_storage[0]);
        const double relative_surface_wetness = clamp_value(
          (sm_surface - smwt_s) / surface_wetness_denominator, 0.0, 1.0
        );
        const double transfer_potential = kd_s_hourly_storm * dt_hr * std::pow(relative_surface_wetness, b_s);
        const double surface_drainable = std::max(0.0, surface_storage - surface_threshold_storage);
        const double transfer = std::min(transfer_potential, std::min(surface_drainable, layer2_room));
        surface_storage -= transfer;
        subsurface_storage[0] += transfer;
        I[t] += transfer;
        double flux[4];
        route_subsurface_step(subsurface_storage, flux, dt_hr, subsurface_depth,
          minimum_subsurface_storage, maximum_subsurface_storage, smwt_ss,
          subsurface_wetness_denominator, kd_ss_hourly, b_ss);
        for (int i = 0; i < 4; ++i) daily_drainage[i] += flux[i];
        const double runoff = std::max(0.0, surface_storage - maximum_storage[0]);
        surface_storage -= runoff;
        Q[t] += runoff;
      }
      Q[t] = std::min(precipitation[t], std::max(0.0, Q[t]));
      P_minus_Q[t] = precipitation[t] - Q[t];
    }

    double storage_pre_et[5], sm_pre_et[5], smss_pre_et_sum = 0.0;
    storage_pre_et[0] = surface_storage;
    for (int i = 0; i < 4; ++i) storage_pre_et[i + 1] = subsurface_storage[i];
    for (int i = 0; i < 5; ++i) sm_pre_et[i] = storage_pre_et[i] / layer_depth[i];
    for (int i = 1; i < 5; ++i) smss_pre_et_sum += storage_pre_et[i];
    const double smss_pre_et = smss_pre_et_sum / 950.0;

    PET[t] = pet[t];
    if (!std::isfinite(PET[t]) || PET[t] < 0.0) PET[t] = 0.0;
    CL_s[t] = clamp_value(
      ((smwt_s - smtd_s) * mr) *
        (1.0 - std::exp(-mr * (sm_pre_et[0] - smtd_s) / std::max(1e-6, smwt_s - smtd_s))),
      0.0, 1.0
    );
    CL_ss[t] = clamp_value(
      ((smwt_ss - smtd_ss) * mr) *
        (1.0 - std::exp(-mr * (smss_pre_et - smtd_ss) / std::max(1e-6, smwt_ss - smtd_ss))),
      0.0, 1.0
    );
    CL[t] = std::sqrt(CL_s[t] * CL_ss[t]);
    const double rh_t = rh_fraction[t];
    double eps_t = epsilon[t];
    if (!std::isfinite(eps_t)) eps_t = 1.0;
    const double ef_ne = rh_t * CL[t];
    const double ef_e = (rh_t * eps_t) / (rh_t * eps_t + 1.0);
    const double ef_t = clamp_value((1.0 - CL[t]) * ef_ne + CL[t] * ef_e, 0.0, 1.0);
    const double et_potential = std::max(0.0, PET[t] * ef_t);

    double availability[5];
    availability[0] = (sm_pre_et[0] - smtd_s) / std::max(1e-6, smwt_s - smtd_s);
    for (int i = 1; i < 5; ++i) {
      availability[i] = (sm_pre_et[i] - smtd_ss) / std::max(1e-6, smwt_ss - smtd_ss);
    }
    double et_preference[5], et_capacity[5], et_layer[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < 5; ++i) {
      availability[i] = clamp_value(availability[i], 0.0, 1.0);
      et_preference[i] = omega[i] * std::pow(availability[i], q_value);
      if (!std::isfinite(et_preference[i])) et_preference[i] = 0.0;
      et_capacity[i] = std::max(0.0, storage_pre_et[i] - minimum_storage[i]);
      if (!std::isfinite(et_capacity[i])) et_capacity[i] = 0.0;
    }

    double residual_et = et_potential;
    while (residual_et > 1e-9) {
      double remaining_capacity[5], active_preference[5], preference_sum = 0.0;
      bool any_active = false;
      for (int i = 0; i < 5; ++i) {
        remaining_capacity[i] = std::max(0.0, et_capacity[i] - et_layer[i]);
        const bool active = remaining_capacity[i] > 1e-9;
        any_active = any_active || active;
        active_preference[i] = active ? et_preference[i] : 0.0;
        preference_sum += active_preference[i];
      }
      if (!any_active) break;
      if (preference_sum <= 0.0) {
        preference_sum = 0.0;
        for (int i = 0; i < 5; ++i) {
          active_preference[i] = remaining_capacity[i] > 1e-9 ? omega[i] : 0.0;
          preference_sum += active_preference[i];
        }
      }
      double addition[5], addition_sum = 0.0;
      for (int i = 0; i < 5; ++i) {
        const double active_share = active_preference[i] / preference_sum;
        addition[i] = std::min(residual_et * active_share, remaining_capacity[i]);
        addition_sum += addition[i];
      }
      if (addition_sum <= 1e-12) break;
      double et_sum = 0.0;
      for (int i = 0; i < 5; ++i) {
        et_layer[i] += addition[i];
        et_sum += et_layer[i];
      }
      residual_et = std::max(0.0, et_potential - et_sum);
    }

    ET1[t] = et_layer[0]; ET2[t] = et_layer[1]; ET3[t] = et_layer[2];
    ET4[t] = et_layer[3]; ET5[t] = et_layer[4];
    double et_sum = 0.0;
    for (int i = 0; i < 5; ++i) et_sum += et_layer[i];
    ET[t] = et_sum;
    if (ET[t] > 0.0) {
      WET_1[t] = et_layer[0] / ET[t]; WET_2[t] = et_layer[1] / ET[t];
      WET_3[t] = et_layer[2] / ET[t]; WET_4[t] = et_layer[3] / ET[t]; WET_5[t] = et_layer[4] / ET[t];
    }

    double raw_wacp[5], raw_wacp_sum = 0.0, wacp[5];
    for (int i = 0; i < 5; ++i) {
      raw_wacp[i] = layer_depth[i] * omega[i] * availability[i];
      if (!std::isfinite(raw_wacp[i])) raw_wacp[i] = 0.0;
      raw_wacp_sum += raw_wacp[i];
    }
    for (int i = 0; i < 5; ++i) {
      wacp[i] = raw_wacp_sum > 0.0 ? raw_wacp[i] / raw_wacp_sum : wacp_default[i];
    }
    Wacp_1[t] = wacp[0]; Wacp_2[t] = wacp[1]; Wacp_3[t] = wacp[2];
    Wacp_4[t] = wacp[3]; Wacp_5[t] = wacp[4];

    surface_storage = storage_pre_et[0] - et_layer[0];
    for (int i = 0; i < 4; ++i) subsurface_storage[i] = storage_pre_et[i + 1] - et_layer[i + 1];
    const std::vector<double>& post_et_dt = rain_today ? remaining_dt : dry_day_dt;
    for (const double dt_hr : post_et_dt) {
      const double sm_surface = surface_storage / 50.0;
      const double layer2_room = std::max(0.0, maximum_subsurface_storage[0] - subsurface_storage[0]);
      const double relative_surface_wetness = clamp_value(
        (sm_surface - smwt_s) / surface_wetness_denominator, 0.0, 1.0
      );
      const double transfer_potential = kd_s_hourly_dry * dt_hr * std::pow(relative_surface_wetness, b_s);
      const double surface_drainable = std::max(0.0, surface_storage - surface_threshold_storage);
      const double transfer = std::min(transfer_potential, std::min(surface_drainable, layer2_room));
      surface_storage -= transfer;
      subsurface_storage[0] += transfer;
      I[t] += transfer;
      double flux[4];
      route_subsurface_step(subsurface_storage, flux, dt_hr, subsurface_depth,
        minimum_subsurface_storage, maximum_subsurface_storage, smwt_ss,
        subsurface_wetness_denominator, kd_ss_hourly, b_ss);
      for (int i = 0; i < 4; ++i) daily_drainage[i] += flux[i];
    }
    D2[t] = daily_drainage[0]; D3[t] = daily_drainage[1];
    D4[t] = daily_drainage[2]; L[t] = daily_drainage[3];

    double sm_final[5];
    sm_final[0] = clamp_value(surface_storage / layer_depth[0], smtd_layer[0], smcap_layer[0]);
    for (int i = 0; i < 4; ++i) {
      sm_final[i + 1] = clamp_value(subsurface_storage[i] / subsurface_depth[i], smtd_layer[i + 1], smcap_layer[i + 1]);
    }
    SMs[t] = sm_final[0]; SM2[t] = sm_final[1]; SM3[t] = sm_final[2];
    SM4[t] = sm_final[3]; SM5[t] = sm_final[4];
    double profile_sum = 0.0, active_profile_sum = 0.0;
    for (int i = 0; i < 5; ++i) {
      profile_sum += sm_final[i] * layer_depth[i];
      active_profile_sum += wacp[i] * sm_final[i];
    }
    SMp[t] = profile_sum / 1000.0;
    SMacp[t] = active_profile_sum;
  }

  return DataFrame::create(
    _["SMacp"] = SMacp, _["SMp"] = SMp, _["SMs"] = SMs,
    _["SM2"] = SM2, _["SM3"] = SM3, _["SM4"] = SM4, _["SM5"] = SM5,
    _["CL"] = CL, _["CL_s"] = CL_s, _["CL_ss"] = CL_ss,
    _["ET"] = ET, _["PET"] = PET, _["P"] = precipitation,
    _["Q"] = Q, _["I"] = I, _["P_minus_Q"] = P_minus_Q,
    _["D2"] = D2, _["D3"] = D3, _["D4"] = D4, _["L"] = L,
    _["ET1"] = ET1, _["ET2"] = ET2, _["ET3"] = ET3, _["ET4"] = ET4, _["ET5"] = ET5,
    _["Wacp_1"] = Wacp_1, _["Wacp_2"] = Wacp_2, _["Wacp_3"] = Wacp_3,
    _["Wacp_4"] = Wacp_4, _["Wacp_5"] = Wacp_5,
    _["WET_1"] = WET_1, _["WET_2"] = WET_2, _["WET_3"] = WET_3,
    _["WET_4"] = WET_4, _["WET_5"] = WET_5, _["q"] = q_output
  );
}
