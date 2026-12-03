/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#ifndef WARPX_PARTICLES_PUSHER_UPDATEMOMENTUMPOLARIMPLICIT_H_
#define WARPX_PARTICLES_PUSHER_UPDATEMOMENTUMPOLARIMPLICIT_H_

#include "Utils/WarpXConst.H"

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

// PICNIC POL_POL rotation in the local (r, theta, z) basis.
// Inputs ending in _n are fixed throughout the particle Picard iteration.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void UpdateMomentumPolarImplicit (
    amrex::ParticleReal& ur, amrex::ParticleReal& utheta, amrex::ParticleReal& uz,
    amrex::ParticleReal ur_n, amrex::ParticleReal utheta_n, amrex::ParticleReal uz_n,
    amrex::ParticleReal er, amrex::ParticleReal etheta, amrex::ParticleReal ez,
    amrex::ParticleReal br, amrex::ParticleReal btheta, amrex::ParticleReal bz,
    amrex::ParticleReal radius_half, amrex::ParticleReal q_over_m,
    amrex::ParticleReal half_dt, bool higuera_cary) noexcept
{
    using namespace amrex::literals;
    constexpr auto inv_c = PhysConst::inv_c_v<amrex::ParticleReal>;
    const auto alpha = half_dt*q_over_m;
    const auto wr = ur_n + alpha*er;
    const auto wt = utheta_n + alpha*etheta;
    const auto wz = uz_n + alpha*ez;
    const auto beta_r = alpha*br;
    const auto beta_t = alpha*btheta;
    const auto beta_z = alpha*bz;
    auto gamma_sq = 1._prt + (wr*wr + wt*wt + wz*wz)*inv_c*inv_c;
    if (higuera_cary) {
        const auto beta_sq = beta_r*beta_r + beta_t*beta_t + beta_z*beta_z;
        const auto sigma = gamma_sq - beta_sq;
        const auto ustar = (wr*beta_r + wt*beta_t + wz*beta_z)*inv_c;
        gamma_sq = 0.5_prt*(sigma + std::sqrt(sigma*sigma + 4._prt*(beta_sq + ustar*ustar)));
    }
    const auto inv_gamma = 1._prt/std::sqrt(gamma_sq);
    const auto tr = inv_gamma*beta_r;
    const auto tt = inv_gamma*beta_t;
    // The previous iterate supplies the angular velocity of the local basis.
    // This term is independent of charge and also rotates a neutral's momentum.
    const auto tz = inv_gamma*(beta_z + half_dt*utheta/radius_half);
    const auto denom = 1._prt + tr*tr + tt*tt + tz*tz;
    const auto wr_prime = wr + wt*tz - wz*tt;
    const auto wt_prime = wt + wz*tr - wr*tz;
    const auto wz_prime = wz + wr*tt - wt*tr;
    ur     = wr + (wt_prime*tz - wz_prime*tt)/denom;
    utheta = wt + (wz_prime*tr - wr_prime*tz)/denom;
    uz     = wz + (wr_prime*tt - wt_prime*tr)/denom;
}

#endif
