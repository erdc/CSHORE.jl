function run = cshore_run(target, varargin)
%CSHORE_RUN  Run a CSHORE case through Julia; return a struct describing the run.
%   run = cshore_run(target, 'name', value, ...)
%   target        a case folder (holding case.cshore), a .cshore file, or an original cshore.f
%                 infile (any file not ending in .cshore/.toml).
%   'julia', 'repo'  where Julia and the model are; see cshore_find_julia.
%   'mode'        '' = what the input says (default); 'extended' / 'cshore_f' override it.
%   'interval_s'  seconds between saved profiles. [] = about 'snapshots' profiles over the run
%                 (default); 0 = every forcing window.
%   'snapshots'   60
%   'outfile'     NetCDF file to write; default output.nc in the input's folder.
%   'composition' true: save the bed composition of runs with several grain sizes.
%   'transport', 'temperature_profile'   false: large optional output fields.
%   'verbose'     true = show the Julia log while it runs; it is always kept in run.log.
%   'check_only'  true = only read and check the input; no run.
%   run has the fields ok, input, folder, outfile, log, mode, kind, morphodynamic, wall_s (the
%   model call), total_s (with Julia's start-up), nsub, nodes, nwindows, residual, tol, gross
%   (sediment budget, m3 per m of shore; the residual is zero to rounding in mode 'extended',
%   a diagnostic in 'cshore_f'). It is also saved as <output>_run.json.
%   Errors: 'cshore:refusal', 'cshore:setup' (installation), 'cshore:run' (with the Julia error).
opt = struct('julia', '', 'repo', '', 'mode', '', 'interval_s', [], 'snapshots', 60, 'outfile', '', ...
             'composition', true, 'transport', false, 'temperature_profile', false, 'verbose', true, ...
             'check_only', false);
opt = cshore_parse_options(opt, varargin, 'cshore_run');
if isstruct(target)
    error('cshore:input', 'cshore_run takes a folder or a file. Write the case first: cshore_write_case(c, folder); cshore_run(folder)');
end
if ~isempty(opt.mode) && ~any(strcmp(opt.mode, {'cshore_f', 'extended'}))
    error('cshore:input', '''mode'' must be '''', ''cshore_f'' or ''extended''.');
end

infile = target;
if exist(target, 'dir') == 7
    infile = fullfile(target, 'case.cshore');
    if exist(infile, 'file') ~= 2
        infile = fullfile(target, 'infile');
    end
    if exist(infile, 'file') ~= 2
        error('cshore:input', '%s holds no case.cshore and no infile. Give the input file itself.', target);
    end
end
d = dir(infile);
if numel(d) ~= 1 || d(1).isdir
    error('cshore:input', 'Input not found: %s', infile);
end
folder = d(1).folder;
infile = fullfile(folder, d(1).name);
if isempty(opt.outfile)
    out = fullfile(folder, 'output.nc');
else
    [od, on, oe] = fileparts(opt.outfile);
    if isempty(od)
        od = pwd;
    end
    if exist(od, 'dir') ~= 7
        mkdir(od);
    end
    dd = dir(od);
    out = fullfile(dd(1).folder, [on oe]);
end
[od, on] = fileparts(out);
if strcmp(on, 'output')
    logfile = fullfile(od, 'run.log');
else
    logfile = fullfile(od, [on '.log']);
end

[julia, repo] = cshore_find_julia(opt.julia, opt.repo);
runner = fullfile(fileparts(mfilename('fullpath')), 'run_case.jl');
if exist(runner, 'file') ~= 2
    error('cshore:setup', 'The Julia runner is missing: %s (it ships beside cshore_run.m).', runner);
end

mode = opt.mode;
if isempty(mode)
    mode = 'file';
end
if isempty(opt.interval_s)
    interval = 'auto';
else
    interval = sprintf('%.10g', opt.interval_s);
end
cmd = ['"' julia '" "--project=' repo '" --startup-file=no "' runner '" "' infile '" --out "' out '"' ...
       ' --mode ' mode ' --interval ' interval sprintf(' --snapshots %d', round(opt.snapshots)) ...
       sprintf(' --composition %d --transport %d --tprofile %d', double(logical(opt.composition)), ...
               double(logical(opt.transport)), double(logical(opt.temperature_profile)))];
if opt.check_only
    cmd = [cmd ' --check'];
end
cmd = [cmd ' 2>&1'];
if ispc
    cmd = ['"' cmd '"'];
end
if opt.verbose
    fprintf('CSHORE: running %s\n', infile);
end
[status, log, total] = cshore_system(cmd, opt.verbose);
if ~opt.check_only
    fid = fopen(logfile, 'w');
    if fid > 0
        fwrite(fid, log);
        fclose(fid);
    end
end

tok = regexp(log, 'RESULT ([^\r\n]*)', 'tokens');
if status ~= 0 || isempty(tok)
    lines = regexp(log, '[^\r\n]+', 'match');
    tail = sprintf('%s\n', lines{max(1, numel(lines) - 24):end});
    msg = regexp(log, 'CSHORE_ERROR_BEGIN\s*(.*?)\s*CSHORE_ERROR_END', 'tokens', 'once');
    if ~isempty(regexp(log, 'Pkg\.instantiate\(\)|not installed properly|does not seem to be installed', 'once'))
        error('cshore:setup', ['The model''s Julia dependencies are not installed yet. Run cshore_setup(''instantiate'', true) ' ...
              'once (a few minutes), or in a terminal:\n    "%s" "--project=%s" -e "using Pkg; Pkg.instantiate()"'], julia, repo);
    elseif isempty(msg)
        error('cshore:run', 'Julia exited with code %d (%s). End of the log:\n%s(full log: %s)', status, infile, tail, logfile);
    elseif ~isempty(strfind(msg{1}, 'does not have')) && ~isempty(strfind(msg{1}, 'mode')) && ~isempty(strfind(msg{1}, 'cshore.f')) %#ok<STREMP>
        error('cshore:refusal', '%s', ['The model refused the input:' char(10) msg{1}]);
    else
        error('cshore:run', '%s', ['CSHORE stopped with an error (' infile '):' char(10) msg{1} char(10) '(full log: ' logfile ')']);
    end
end
r = struct();
kv = regexp(tok{end}{1}, '(\w+)=(\S+)', 'tokens');
for k = 1:numel(kv)
    if strcmp(kv{k}{1}, 'out')
        break
    end
    num = str2double(kv{k}{2});
    if isnan(num) && ~strcmpi(kv{k}{2}, 'nan')
        r.(kv{k}{1}) = kv{k}{2};
    else
        r.(kv{k}{1}) = num;
    end
end
run = struct('ok', true, 'input', infile, 'folder', folder, 'outfile', out, 'log', logfile, ...
             'mode', getf(r, 'mode', ''), 'kind', getf(r, 'kind', ''), ...
             'morphodynamic', getf(r, 'morphodynamic', 0) ~= 0, 'wall_s', getf(r, 'wall_s', NaN), ...
             'total_s', total, 'nsub', getf(r, 'nsub', NaN), 'nodes', getf(r, 'nodes', NaN), ...
             'nwindows', getf(r, 'nwindows', NaN), 'residual', getf(r, 'residual', NaN), ...
             'tol', getf(r, 'tol', NaN), 'gross', getf(r, 'gross', NaN));
if opt.check_only
    run.outfile = '';
    return
end
try
    fid = fopen(fullfile(od, [on '_run.json']), 'w');
    fprintf(fid, '%s', jsonencode(run));
    fclose(fid);
catch
end
if opt.verbose
    fprintf('CSHORE: done, mode %s, %d nodes, model %.1f s (with Julia start-up %.1f s)', run.mode, run.nodes, ...
            run.wall_s, total);
    if run.morphodynamic && isfinite(run.residual)
        fprintf(', sediment budget residual %.1e m3/m of %.1f moved', run.residual, run.gross);
    end
    fprintf('\n        output: %s\n', out);
end
end

function v = getf(s, name, default)
if isfield(s, name)
    v = s.(name);
else
    v = default;
end
end
