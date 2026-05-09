# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
io/output.jl — Output file writers (OBPROF, OSETUP, OCROSS, OLONG, OENERG,
OTRANS, OWETDY, ODOC).

The FORTRAN version writes 8+ files with specific FORMAT specifiers per row.
Column order and significant-figure formatting must match for parity tests.
==============================================================================#

"""
    write_outputs(state, config, itime, l; outdir=".")

Writes one record per call for each output file (OBPROF, OSETUP, OCROSS,
OLONG, OENERG, OTRANS, OWETDY, ODOC). Not yet implemented.
"""
function write_outputs(state::CshoreState, config::CshoreConfig,
                       itime::Int, l::Int; outdir::AbstractString=".")
    error("write_outputs not yet implemented")
end

"""
    open_output_files(basename::AbstractString; outdir=".") -> Dict{Symbol,IOStream}

Opens the standard set of CSHORE output files for writing. Not yet implemented.
"""
function open_output_files(basename::AbstractString; outdir::AbstractString=".")
    error("open_output_files not yet implemented")
end
