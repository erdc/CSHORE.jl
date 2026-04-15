#==============================================================================
porous.jl — Porous-layer flow (IPERM=1).

Port (TODO Phase 2):
  - POFLOW (line 3872-3919) — porous-layer infiltration/seepage
==============================================================================#

"""
    porous_flow!(state, config, j, l) — TODO Phase 2

Port of FORTRAN SUBROUTINE POFLOW. Computes porous-layer velocity moments
UPMEAN, UPSTD and dissipation DPSTA for porous revetments or gravel beaches.
Only called when `config.options.iperm == 1`.
"""
function porous_flow!(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    error("porous_flow! not yet implemented — see FORTRAN lines 3872-3919")
end
