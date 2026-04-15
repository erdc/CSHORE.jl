#==============================================================================
io/output.jl — Output file writers (OBPROF, OSETUP, OCROSS, OLONG, OENERG,
OTRANS, OWETDY, ODOC).

Port target: FORTRAN SUBROUTINE OUTPUT (line 3163-3871). The FORTRAN version
writes 8+ files with specific FORMAT specifiers per row. For the Julia port
to produce byte-comparable output (needed for FORTRAN parity tests), we must
match the column order and significant-figure formatting exactly.
==============================================================================#

"""
    write_outputs(state, config, itime, l; outdir=".") — TODO Phase 1.5

Port of FORTRAN SUBROUTINE OUTPUT. Writes one record per call for each
output file. Signature mirrors the FORTRAN CALL OUTPUT(ITIME, L, ITEQO, ICONV).

TODO: implement OBPROF first (the profile time series — easiest parity target),
then fill in OSETUP, OCROSS, OLONG, OENERG, OTRANS, OWETDY, ODOC.
"""
function write_outputs(state::CshoreState, config::CshoreConfig,
                       itime::Int, l::Int; outdir::AbstractString=".")
    error("write_outputs not yet implemented — see FORTRAN SUBROUTINE OUTPUT, lines 3163-3871")
end

"""
    open_output_files(basename::AbstractString; outdir=".") -> Dict{Symbol,IOStream}

Port of FORTRAN SUBROUTINE OPENER (line 1348-1405). Opens the standard set
of CSHORE output files for writing.
"""
function open_output_files(basename::AbstractString; outdir::AbstractString=".")
    error("open_output_files not yet implemented — see FORTRAN SUBROUTINE OPENER, lines 1348-1405")
end
