# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    read_config(path; kwargs...) -> CshoreConfig

Read by format: a directory → `read_xbeach_params`; `.toml` / `.cshore` → `read_cshorejl`; a `.txt` file with
`name = value` lines (an XBeach params file) → `read_xbeach_params` on its folder with that file; anything else
(a cshore.f infile) → `read_infile`. Keyword arguments (e.g. `mode = :cshore_f` | `:extended`) go to that
reader. The command line (`cshore`) reads its config with this function.
"""
function read_config(path::AbstractString; kwargs...)
    if isdir(path)
        return read_xbeach_params(path; kwargs...)
    end
    isfile(path) || throw(ArgumentError("read_config: path not found: $path"))
    ext = lowercase(splitext(path)[2])
    if ext in (".toml", ".cshore")
        return read_cshorejl(path; kwargs...)
    elseif ext == ".txt" && _is_xbeach_params(path)
        return read_xbeach_params(dirname(abspath(path)); params_file = basename(path), kwargs...)
    end
    return read_infile(path; kwargs...)
end

_is_xbeach_params(path::AbstractString) =
    any(l -> occursin(r"^\s*[A-Za-z_][A-Za-z0-9_]*\s*=", l), _text_lines(path))
