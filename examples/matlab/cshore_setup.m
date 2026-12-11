function info = cshore_setup(varargin)
%CSHORE_SETUP  Check that Julia starts and the CSHORE model loads.
%   info = cshore_setup('name', value, ...)   info has the fields julia and repo
%   'julia', 'repo'   use this Julia / this copy of the model; see cshore_find_julia
%   'instantiate'     true = first install the model's Julia dependencies (once; a few minutes)
%   The check reads ../inputs/minimal_default.cshore with the model (no run).
opt = cshore_parse_options(struct('julia', '', 'repo', '', 'instantiate', false, 'verbose', true), varargin, ...
                           'cshore_setup');
[julia, repo] = cshore_find_julia(opt.julia, opt.repo);
if opt.instantiate
    fprintf('Installing the model''s Julia dependencies (once; a few minutes) ...\n');
    cmd = ['"' julia '" "--project=' repo '" -e "using Pkg; Pkg.instantiate()" 2>&1'];
    if ispc
        cmd = ['"' cmd '"'];
    end
    [status, out] = cshore_system(cmd, opt.verbose);
    if status ~= 0
        error('cshore:setup', 'Pkg.instantiate() failed:\n%s', out);
    end
end
if opt.verbose
    fprintf('Checking Julia and CSHORE (the first time precompiles: one to a few minutes) ...\n');
end
sample = fullfile(fileparts(mfilename('fullpath')), '..', 'inputs', 'minimal_default.cshore');
cshore_run(sample, 'julia', julia, 'repo', repo, 'check_only', true, 'verbose', false);
info = struct('julia', julia, 'repo', repo);
if opt.verbose
    fprintf('  Julia : %s\n  CSHORE: %s\n', julia, repo);
end
end
