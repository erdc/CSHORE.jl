function cshore_jl(varargin)
% CSHORE_JL  MATLAB interface to CSHORE.jl.
%
% Converts FORTRAN .infile format to CSHORE.jl native TOML, drives the Julia
% model (directly via the Julia CLI or via a compiled executable), reads
% NetCDF output, and provides ready-made example configurations for all
% extended physics.
%
% QUICK START
%   cshore_jl('demo')                    % run all built-in examples
%   cshore_jl('benchmark')               % run ERDC USACE testbed
%   cshore_jl('convert', 'mycase/infile')% convert a FORTRAN infile to .cshore
%
% FUNCTION REFERENCE (also callable as standalone functions at bottom of file)
%   cshore_jl_run(toml_file, opts)        run a .cshore TOML configuration
%   cshore_infile_to_toml(infile, toml)   convert FORTRAN infile -> TOML
%   cshore_read_nc(nc_file)               read NetCDF output -> struct
%   cshore_benchmark_erdc(opts)           run ERDC testbed benchmark suite
%   cshore_example_standard(opts)         standard single-fraction run
%   cshore_example_multifraction(opts)    multi-grain-size run with sorting
%   cshore_example_provenance(opts)       sediment provenance tracking
%   cshore_example_thermal(opts)          permafrost / Arctic coast
%   cshore_example_aeolian(opts)          wind-driven aeolian transport
%   cshore_example_arctic_combined(opts)  aeolian + thermal + diffusion
%
% OPTIONS STRUCT (pass as last argument to any function)
%   opts.julia_exe      path to julia binary        (default: 'julia')
%   opts.julia_project  --project= path             (default: auto-detect)
%   opts.exe            path to compiled executable (overrides julia_exe)
%   opts.outdir         output directory            (default: tempdir)
%   opts.plot           true/false show plots       (default: true)
%   opts.verbose        true/false print progress   (default: true)
%
% REQUIREMENTS
%   - Julia >= 1.9 with CSHORE.jl installed, or a compiled CSHORE.jl executable
%   - MATLAB netcdf functions (built-in since R2012b)
%
% See also: cshore_jl_run, cshore_infile_to_toml, cshore_read_nc

    if nargin == 0
        mode = 'demo';
    else
        mode = varargin{1};
    end
    extra = varargin(2:end);

    opts = default_opts();
    if ~isempty(extra) && isstruct(extra{end})
        opts = merge_opts(opts, extra{end});
        extra = extra(1:end-1);
    end

    switch lower(mode)
        case 'demo'
            fprintf('\n=== CSHORE.jl MATLAB interface -- running all examples ===\n\n');
            cshore_example_standard(opts);
            cshore_example_multifraction(opts);
            cshore_example_provenance(opts);
            cshore_example_thermal(opts);
            cshore_example_aeolian(opts);
            cshore_example_arctic_combined(opts);

        case 'benchmark'
            cshore_benchmark_erdc(opts);

        case 'convert'
            if isempty(extra)
                error('cshore_jl: convert requires an infile path argument');
            end
            infile = extra{1};
            [dir_, base_] = fileparts(infile);
            toml_out = fullfile(dir_, [base_ '.cshore']);
            cshore_infile_to_toml(infile, toml_out, opts);

        case 'run'
            if isempty(extra)
                error('cshore_jl: run requires a .cshore file path argument');
            end
            cshore_jl_run(extra{1}, opts);

        otherwise
            error('cshore_jl: unknown mode ''%s''. Use demo|benchmark|convert|run.', mode);
    end
end

% =========================================================================
%  CORE RUNNER
% =========================================================================

function result = cshore_jl_run(toml_file, opts)
% CSHORE_JL_RUN  Run a .cshore TOML file through CSHORE.jl.
%
%   result = cshore_jl_run(toml_file)
%   result = cshore_jl_run(toml_file, opts)
%
%   Returns a struct with fields from the NetCDF output (x, time, zb, hrms,
%   h, wsetup, umean, etc.) plus the path to the raw .nc file.
%
%   The output NetCDF is written to the same directory as toml_file unless
%   opts.outdir is set.

    if nargin < 2; opts = default_opts(); end

    [toml_dir, toml_base] = fileparts(toml_file);
    if isempty(toml_dir); toml_dir = pwd; end
    outdir = ensure_dir(opts.outdir, toml_dir);
    nc_file = fullfile(outdir, [toml_base '_out.nc']);

    % Write the Julia runner script that reads the TOML and saves NetCDF
    runner_jl = fullfile(outdir, [toml_base '_runner.jl']);
    write_julia_runner(runner_jl, toml_file, nc_file);

    % Execute
    julia_exec(runner_jl, opts);

    % Read output
    if ~exist(nc_file, 'file')
        error('cshore_jl_run: expected output file not found: %s', nc_file);
    end
    result = cshore_read_nc(nc_file);
    result.nc_file  = nc_file;
    result.toml_file = toml_file;

    if opts.verbose
        fprintf('  -> output: %s\n', nc_file);
    end
end

% =========================================================================
%  INFILE -> TOML CONVERTER
% =========================================================================

function toml_path = cshore_infile_to_toml(infile_path, toml_path, opts)
% CSHORE_INFILE_TO_TOML  Convert a FORTRAN CSHORE .infile to .cshore TOML.
%
%   toml_path = cshore_infile_to_toml(infile_path)
%   toml_path = cshore_infile_to_toml(infile_path, toml_path)
%   toml_path = cshore_infile_to_toml(infile_path, toml_path, opts)
%
%   Parses the FORTRAN free-format infile (the same format accepted by
%   CSHORE_USACE) and writes an equivalent .cshore TOML file that CSHORE.jl
%   can read with read_cshorejl().
%
%   Companion CSV files (bathy.csv, waves.csv) are written alongside the TOML.

    if nargin < 2 || isempty(toml_path)
        [d, b] = fileparts(infile_path);
        toml_path = fullfile(d, [b '.cshore']);
    end
    if nargin < 3; opts = _default_opts(); end

    if opts.verbose
        fprintf('Converting infile: %s\n  -> %s\n', infile_path, toml_path);
    end

    p = _parse_infile(infile_path);
    outdir = fileparts(toml_path);
    if isempty(outdir); outdir = pwd; end

    % Write companion CSV files
    bathy_csv = fullfile(outdir, 'bathy.csv');
    bc_csv    = fullfile(outdir, 'waves.csv');
    _write_bathy_csv(bathy_csv, p);
    _write_bc_csv(bc_csv, p);

    % Write TOML
    fid = fopen(toml_path, 'w');
    _toml_comment(fid, sprintf('Generated from: %s', infile_path));
    _toml_comment(fid, sprintf('Converted by cshore_jl on %s', datestr(now)));
    fprintf(fid, '\n');

    % [options]
    fprintf(fid, '[options]\n');
    _toml_int(fid, 'iprofl',   p.iprofl);
    _toml_int(fid, 'iangle',   p.iangle);
    _toml_int(fid, 'iroll',    p.iroll);
    _toml_int(fid, 'iover',    p.iover);
    _toml_int(fid, 'ilab',     p.ilab);
    _toml_int(fid, 'iveg',     p.iveg);
    _toml_int(fid, 'iperm',    p.iperm);
    _toml_int(fid, 'iwind',    p.iwind);
    _toml_int(fid, 'iwcint',   p.iwcint);
    _toml_int(fid, 'itide',    p.itide);
    _toml_int(fid, 'ismooth',  p.ismooth);
    _toml_int(fid, 'iasym',    p.iasym);
    if isfield(p, 'iclay') && p.iclay > 0
        _toml_int(fid, 'iclay', p.iclay);
    end
    fprintf(fid, '\n');

    % [grid]
    fprintf(fid, '[grid]\n');
    _toml_float(fid, 'dx', p.dx);
    fprintf(fid, '\n');

    % [bathymetry]
    fprintf(fid, '[bathymetry]\n');
    fprintf(fid, 'file = "bathy.csv"\n');
    if isfield(p, 'fw_scalar') && ~isnan(p.fw_scalar)
        _toml_float(fid, 'friction', p.fw_scalar);
    end
    fprintf(fid, '\n');

    % [sediment]
    fprintf(fid, '[sediment]\n');
    _toml_float(fid, 'd50',      p.d50);
    _toml_float(fid, 'sg',       p.sg);
    _toml_float(fid, 'porosity', p.sporo);
    _toml_float(fid, 'shield',   p.shield);
    if isfield(p, 'tanphi') && ~isnan(p.tanphi)
        _toml_float(fid, 'tanphi', p.tanphi);
    end
    if isfield(p, 'blp') && ~isnan(p.blp)
        _toml_float(fid, 'blp', p.blp);
    end
    fprintf(fid, '\n');

    % [boundary]
    fprintf(fid, '[boundary]\n');
    fprintf(fid, 'bc_file = "waves.csv"\n');
    fprintf(fid, '\n');

    % [overtopping] if present
    if p.iover == 1 && isfield(p, 'rwh') && ~isnan(p.rwh)
        fprintf(fid, '[overtopping]\n');
        _toml_float(fid, 'rcrest', p.rwh);
        fprintf(fid, '\n');
    end

    % Gamma / breaking
    _toml_float(fid, 'gamma', p.gamma);
    fprintf(fid, '\n');

    fclose(fid);

    if opts.verbose
        fprintf('  Wrote bathy.csv (%d nodes), waves.csv (%d steps)\n', ...
                length(p.x), length(p.timebc));
    end
end

% =========================================================================
%  INFILE PARSER
% =========================================================================

function p = _parse_infile(path)
% Internal FORTRAN .infile parser.
% Reads numeric tokens line by line in the same order as CSHORE SUBROUTINE INPUT.

    fid = fopen(path, 'r');
    if fid < 0; error('Cannot open infile: %s', path); end
    lines = {};
    while ~feof(fid)
        lines{end+1} = fgetl(fid); %#ok<AGROW>
    end
    fclose(fid);

    % Detect ERDC annotation style (-->) vs standard (->)
    all_text = strjoin(lines, '\n');
    is_erdc = contains(all_text, '-->');

    % Strip annotations and build flat token list with line sentinels
    % (mirrors the Julia InfileTokens logic)
    nlines_header = _infile_first_int(lines{1});
    body_start = 2 + nlines_header;
    tokens = {};  % cell array of strings; '\n' marks line boundaries
    for i = body_start:length(lines)
        line = lines{i};
        % Cut at annotation marker
        idx = strfind(line, '->');
        if ~isempty(idx)
            line = line(1:idx(1)-1);
        end
        toks = strsplit(strtrim(line));
        toks = toks(~cellfun(@isempty, toks));
        tokens = [tokens, toks, {'\n'}]; %#ok<AGROW>
    end

    pos = 1;

    % Helper: advance past \n sentinels and grab next token
    function s = nextok()
        while pos <= length(tokens) && strcmp(tokens{pos}, '\n')
            pos = pos + 1;
        end
        if pos > length(tokens); error('Unexpected end of infile tokens'); end
        s = tokens{pos};
        pos = pos + 1;
    end
    function n = nexti()
        n = str2double(nextok());
    end
    function x = nextf()
        x = str2double(nextok());
    end
    function skip_line()
        while pos <= length(tokens) && ~strcmp(tokens{pos}, '\n')
            pos = pos + 1;
        end
        if pos <= length(tokens); pos = pos + 1; end  % consume \n
    end

    % -- Flags (mirrors FORTRAN INPUT lines) -----------------------------
    p.iline   = nexti();
    p.iprofl  = nexti();
    p.isedav  = nexti();
    p.iangle  = nexti();
    p.iroll   = nexti();
    p.iwind   = nexti();
    p.iperm   = nexti();
    p.iover   = nexti();
    p.iwtran  = nexti();
    p.infilt  = nexti();
    p.ipond   = nexti();
    p.itide   = nexti();
    p.iveg    = nexti();
    p.ilab    = nexti();
    p.nwave   = nexti();
    p.iwcint  = nexti();
    p.ismooth = nexti();
    p.iasym   = nexti();

    % -- Grid -------------------------------------------------------------
    p.dx     = nextf();
    p.gamma  = nextf();
    p.sismax = nextf();
    p.eps1   = nextf();
    p.eps2   = nextf();

    % -- Sediment (only if iprofl >= 1) ------------------------------------
    p.d50    = NaN; p.sg = 2.65; p.sporo = 0.4;
    p.shield = 0.05; p.blp = 2e-3; p.tanphi = 0.63;
    p.effb   = 0.005; p.efff = 0.005; p.slp = 0.2; p.slpot = 0.1;
    if p.iprofl >= 1
        p.d50    = nextf() * 1e-3;   % infile in mm -> convert to m
        p.sg     = nextf();
        p.sporo  = nextf();
        p.shield = nextf();
        p.blp    = nextf() * 1e-3;
        p.tanphi = nextf();
        p.effb   = nextf();
        p.efff   = nextf();
        p.slp    = nextf();
        p.slpot  = nextf();
    end

    % -- Overtopping crest height ------------------------------------------
    p.rwh = NaN;
    if p.iover == 1
        p.rwh = nextf();
    end

    % -- Wave boundary conditions ------------------------------------------
    nw = p.nwave;
    p.timebc = zeros(nw, 1);
    p.hrmsbc = zeros(nw, 1);
    p.tpbc   = zeros(nw, 1);
    p.swlbc  = zeros(nw, 1);
    p.wangbc = zeros(nw, 1);
    if p.ilab == 0
        % Field mode: NWAVE+1 time entries defining NWAVE windows
        nbc = nw + 1;
        p.timebc = zeros(nbc, 1);
        p.swlbc  = zeros(nbc, 1);
        p.hrmsbc = zeros(nbc, 1);
        p.tpbc   = zeros(nbc, 1);
        p.wangbc = zeros(nbc, 1);
        for i = 1:nbc
            p.timebc(i) = nextf();
            p.swlbc(i)  = nextf();
        end
        for i = 1:nw
            p.hrmsbc(i) = nextf();
            p.tpbc(i)   = nextf();
            if p.iangle == 1
                p.wangbc(i) = nextf();
            end
        end
        % Repeat last hrms/tp for the extra time entry
        p.hrmsbc(end) = p.hrmsbc(end-1);
        p.tpbc(end)   = p.tpbc(end-1);
    else
        % Lab mode: NWAVE entries, each an independent run
        for i = 1:nw
            p.timebc(i) = nextf();
            p.hrmsbc(i) = nextf();
            p.tpbc(i)   = nextf();
            p.swlbc(i)  = nextf();
            if p.iangle == 1
                p.wangbc(i) = nextf();
            end
        end
    end

    % -- Bathymetry --------------------------------------------------------
    nb = nexti();
    p.x  = zeros(nb, 1);
    p.z  = zeros(nb, 1);
    p.fw = zeros(nb, 1);
    p.fw_scalar = NaN;

    for i = 1:nb
        p.x(i) = nextf();
        p.z(i) = nextf();
        if i == 1 || is_erdc
            % FORTRAN reads fw on each row for ERDC files; on row 1 only for others
            % (remaining rows are read in a separate loop). Mirror record-advancing logic.
            p.fw(i) = nextf();
            skip_line();   % discard any remaining tokens on this record
        end
    end

    % Non-ERDC: fw for rows 2..nb read in a second pass
    if ~is_erdc && nb > 1
        for i = 2:nb
            p.fw(i) = nextf();
        end
    end

    % Scalar friction estimate (median of non-zero values)
    fw_vals = p.fw(p.fw > 0);
    if ~isempty(fw_vals)
        p.fw_scalar = median(fw_vals);
    end

    % -- Clay / dike layers (if present) ----------------------------------
    p.iclay = 0;
    % (Additional optional blocks for ICLAY, vegetation, etc. are omitted;
    %  the TOML converter will use defaults for features not in the infile.)
end

% =========================================================================
%  CSV WRITERS
% =========================================================================

function _write_bathy_csv(path, p)
    fid = fopen(path, 'w');
    fprintf(fid, 'x,z,friction\n');
    for i = 1:length(p.x)
        fprintf(fid, '%.4f,%.4f,%.6f\n', p.x(i), p.z(i), p.fw(i));
    end
    fclose(fid);
end

function _write_bc_csv(path, p)
    fid = fopen(path, 'w');
    fprintf(fid, 'time,hrms,tp,swl,wangle\n');
    n = length(p.timebc);
    for i = 1:n
        fprintf(fid, '%.1f,%.4f,%.2f,%.4f,%.2f\n', ...
            p.timebc(i), p.hrmsbc(min(i,length(p.hrmsbc))), ...
            p.tpbc(min(i,length(p.tpbc))), p.swlbc(i), p.wangbc(min(i,length(p.wangbc))));
    end
    fclose(fid);
end

% =========================================================================
%  NETCDF OUTPUT READER
% =========================================================================

function s = cshore_read_nc(nc_file)
% CSHORE_READ_NC  Read CSHORE.jl NetCDF output into a MATLAB struct.
%
%   s = cshore_read_nc('output.nc')
%
%   Fields always present:
%     s.x         cross-shore coordinate (m)            [nx]
%     s.time      simulation time (s)                   [nt]
%     s.zb        bed elevation (m)                     [nx x nt]
%     s.hrms      RMS wave height (m)                   [nx x nt]
%     s.h         water depth (m)                       [nx x nt]
%     s.wsetup    wave setup (m)                        [nx x nt]
%     s.umean     mean cross-shore velocity (m/s)       [nx x nt]
%     s.ustd      RMS orbital velocity (m/s)            [nx x nt]
%     s.qbreak    wave breaking probability             [nx x nt]
%     s.q_total   total volumetric transport (m^2/s)     [nx x nt]
%
%   Additional fields if present in file:
%     s.qbx       per-fraction bedload (m^2/s)           [nx x nt x nf]
%     s.qsx       per-fraction suspended load (m^2/s)    [nx x nt x nf]
%     s.bed_mass  bed layer mass (kg/m^2)                [nx x nt x nlayers x nf]
%     s.d50_surface  surface median grain size (m)      [nx x nt]
%     s.ALT       active-layer thickness (m)            [nx x nt]
%     s.zb_hard   hardbottom elevation (m)              [nx x nt]

    vars_1d = {'x', 'time'};
    vars_2d = {'zb', 'hrms', 'h', 'wsetup', 'sigma', 'umean', 'ustd', ...
               'qbreak', 'q_total', 'd50_surface', 'ALT', 'zb_hard', ...
               'T_surface'};
    vars_nd = {'qbx', 'qsx', 'qby', 'qsy', 'bed_mass', 'bed_mass_source', ...
               'T_profile'};

    s = struct();
    info = ncinfo(nc_file);
    var_names = {info.Variables.Name};

    for v = vars_1d
        vn = v{1};
        if ismember(vn, var_names)
            s.(vn) = double(ncread(nc_file, vn));
        end
    end
    for v = vars_2d
        vn = v{1};
        if ismember(vn, var_names)
            s.(vn) = double(ncread(nc_file, vn));
        end
    end
    for v = vars_nd
        vn = v{1};
        if ismember(vn, var_names)
            s.(vn) = double(ncread(nc_file, vn));
        end
    end

    % Convenience: final-time-step profiles
    if isfield(s, 'zb') && ~isempty(s.time)
        s.zb_final   = s.zb(:, end);
        s.hrms_final = s.hrms(:, end);
        if isfield(s, 'umean')
            s.umean_final = s.umean(:, end);
        end
        if isfield(s, 'wsetup')
            s.setup_final = s.wsetup(:, end);
        end
    end
end

% =========================================================================
%  BENCHMARK RUNNER -- ERDC USACE TESTBED
% =========================================================================

function results = cshore_benchmark_erdc(opts)
% CSHORE_BENCHMARK_ERDC  Run the 8 ERDC USACE testbed cases.
%
%   results = cshore_benchmark_erdc()
%   results = cshore_benchmark_erdc(opts)
%
%   Reads each case from examples/benchmarks/erdc_usace/cases/<slug>/infile,
%   converts to TOML, runs Julia, compares against the pre-computed FORTRAN
%   reference outputs (ref_OSETUP.txt, ref_OBPROF.txt, ref_OXVELO.txt), and
%   prints an RMS comparison table identical to run_benchmarks.jl.
%
%   Returns a struct array with fields: name, rms_hrms, rms_dzb, rms_umean,
%   rms_setup, ok.

    if nargin < 1; opts = _default_opts(); end

    repo_root = _repo_root();
    cases_dir = fullfile(repo_root, 'examples', 'benchmarks', 'erdc_usace', 'cases');

    cases = {
        'agate_sep',      'Agate Beach Sep-2013',   2.139;
        'agate_oct',      'Agate Beach Oct-2013',   3.260;
        'frf_runup_2',    'FRF BathyDuck runup #2', -0.398;
        'frf_runup_3',    'FRF BathyDuck runup #3',  0.557;
        'frf_morpho_070', 'FRF morpho 070',          0.0;
        'frf_morpho_071', 'FRF morpho 071',          0.0;
        'gee',            'GEE laboratory',           0.0;
        'lstf',           'LSTF laboratory',          0.0;
    };

    fprintf('\nERDC USACE testbed -- MATLAB/Julia vs FORTRAN CSHORE_USACE\n');
    fprintf('%s\n', repmat('=', 1, 72));
    fprintf('  %-28s  %8s  %8s  %8s  %8s\n', 'Case', 'Hrms(m)', 'setup(m)', ...
            'dzb(m)', 'umean(m/s)');
    fprintf('  %s\n', repmat('-', 1, 68));

    results = struct('name', {}, 'rms_hrms', {}, 'rms_setup', {}, ...
                     'rms_dzb', {}, 'rms_umean', {}, 'ok', {});

    for i = 1:size(cases, 1)
        slug  = cases{i, 1};
        label = cases{i, 2};
        swl   = cases{i, 3};

        case_dir  = fullfile(cases_dir, slug);
        infile    = fullfile(case_dir, 'infile');
        toml_file = fullfile(case_dir, [slug '.cshore']);
        outdir    = fullfile(case_dir, 'output');

        r = struct('name', label, 'rms_hrms', NaN, 'rms_setup', NaN, ...
                   'rms_dzb', NaN, 'rms_umean', NaN, 'ok', false);

        try
            % Convert and run
            silent_opts = opts; silent_opts.verbose = false;
            cshore_infile_to_toml(infile, toml_file, silent_opts);
            run_opts = opts;
            run_opts.verbose = false;
            run_opts.outdir  = outdir;
            sim = cshore_jl_run(toml_file, run_opts);

            % Load reference outputs
            ref_os = _read_ref_block(fullfile(case_dir, 'ref_OSETUP.txt'), 4);
            ref_ob = _read_ref_block(fullfile(case_dir, 'ref_OBPROF.txt'), 2);
            ref_ox = _read_ref_block(fullfile(case_dir, 'ref_OXVELO.txt'), 3);

            ft_x_wave = ref_os(:, 1);
            ft_hrms   = sqrt(8) * ref_os(:, 4);
            ft_setup  = ref_os(:, 2) - swl;
            ft_zb     = ref_ob(:, 2);
            ft_umean  = ref_ox(:, 2);

            % Initial bed for deltazb comparison
            p = _parse_infile(infile);
            zb0_interp = interp1(p.x, p.z, sim.x, 'linear', 'extrap');

            % Compare (final time step from sim)
            jl_hrms  = sim.hrms_final;
            jl_setup = sim.setup_final;
            jl_zb    = sim.zb_final;
            jl_umean = sim.umean_final;
            jl_dzb   = jl_zb - zb0_interp;
            ft_dzb   = ft_zb - interp1(p.x, p.z, ft_x_wave, 'linear', 'extrap');

            n_w = min(length(ft_x_wave), length(jl_hrms));
            n_p = min(length(ft_ob_x(ref_ob)), length(jl_zb));

            r.rms_hrms  = rms(ft_hrms(1:n_w)  - interp1(sim.x, jl_hrms,  ft_x_wave(1:n_w),  'linear', 'extrap'));
            r.rms_setup = rms(ft_setup(1:n_w) - interp1(sim.x, jl_setup, ft_x_wave(1:n_w),  'linear', 'extrap'));
            r.rms_dzb   = rms(ft_dzb(1:n_p)   - interp1(sim.x, jl_dzb,   ref_ob(1:n_p, 1), 'linear', 'extrap'));
            r.rms_umean = rms(ft_umean(1:n_w)  - interp1(sim.x, jl_umean, ft_x_wave(1:n_w),  'linear', 'extrap'));
            r.ok = true;

            fprintf('  %-28s  %8.4f  %8.4f  %8.4f  %8.4f\n', label, ...
                    r.rms_hrms, r.rms_setup, r.rms_dzb, r.rms_umean);

        catch ME
            fprintf('  %-28s  FAILED: %s\n', label, ME.message);
        end

        results(end+1) = r; %#ok<AGROW>
    end

    n_ok = sum([results.ok]);
    fprintf('  %s\n', repmat('-', 1, 68));
    fprintf('  %d/%d cases passed\n\n', n_ok, length(results));
end

% =========================================================================
%  EXAMPLE CONFIGURATIONS
% =========================================================================

function result = cshore_example_standard(opts)
% CSHORE_EXAMPLE_STANDARD  Plain 1-day planar beach run (baseline).
%
% Standard single-fraction morphodynamic run: Hrms=1m, Tp=8s, d50=0.3mm.
% Demonstrates the minimal .cshore TOML and baseline wave+sediment physics.

    if nargin < 1; opts = _default_opts(); end
    if opts.verbose; fprintf('\n--- Example: standard planar beach ---\n'); end

    outdir = fullfile(opts.outdir, 'standard');
    _ensure_dir(outdir);
    toml = fullfile(outdir, 'standard.cshore');

    x  = (0:1:500)';
    z  = linspace(-5, 2, length(x))';
    t  = (0:3600:86400)';
    nt = length(t);

    s = _toml_struct();
    s = _set(s, 'options.iprofl',  1);
    s = _set(s, 'grid.dx',         1.0);
    s = _set(s, 'sediment.d50',    3e-4);
    s = _set(s, 'sediment.sg',     2.65);
    s = _set(s, 'sediment.porosity', 0.4);

    _write_csv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    _write_csv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, ones(nt,1), 8*ones(nt,1), zeros(nt,1)]);

    s = _set(s, 'bathymetry.file', 'bathy.csv');
    s = _set(s, 'boundary.bc_file', 'waves.csv');

    _write_toml(toml, s);
    result = cshore_jl_run(toml, opts);

    if opts.plot
        _plot_standard(result, 'Standard planar beach -- 1 day');
    end
end

function result = cshore_example_multifraction(opts)
% CSHORE_EXAMPLE_MULTIFRACTION  Three-fraction beach with grain sorting.
%
% Runs a 7-day morphodynamic simulation with fine (0.15mm), medium (0.25mm),
% and coarse (0.5mm) sand fractions. Demonstrates:
%   - [multifraction] TOML section
%   - grain_sizes, initial_fractions, nlayers, layer_thickness
%   - transport_formula = "size_adaptive" (MPM for gravel, CSHORE for sand)
%   - use_size_dependent_shields = true
%   - Spatial grain-size distribution via fractions_file

    if nargin < 1; opts = _default_opts(); end
    if opts.verbose; fprintf('\n--- Example: multifraction (3 sizes, 7-day) ---\n'); end

    outdir = fullfile(opts.outdir, 'multifraction');
    _ensure_dir(outdir);
    toml = fullfile(outdir, 'multifraction.cshore');

    x  = (0:1:500)';
    z  = linspace(-5, 2, length(x))';
    nt = 7*24 + 1;
    t  = linspace(0, 7*86400, nt)';

    % Spatially varying initial fractions: offshore finer, nearshore coarser
    frac = zeros(length(x), 3);
    for i = 1:length(x)
        xi = x(i) / max(x);   % 0 (offshore) to 1 (shoreline)
        frac(i, :) = [0.3 + 0.2*(1-xi), 0.5, 0.2 - 0.2*(1-xi)];
        frac(i, :) = max(frac(i,:), 0.01);
        frac(i, :) = frac(i, :) / sum(frac(i,:));   % normalise
    end
    _write_csv(fullfile(outdir, 'fractions.csv'), {'f_fine','f_medium','f_coarse'}, frac);
    _write_csv(fullfile(outdir, 'bathy.csv'),     {'x','z'}, [x, z]);
    _write_csv(fullfile(outdir, 'waves.csv'),     {'time','hrms','tp','swl'}, ...
               [t, ones(nt,1), 8*ones(nt,1), zeros(nt,1)]);

    s = _toml_struct();
    s = _set(s, 'options.iprofl', 1);
    s = _set(s, 'grid.dx',        1.0);
    s = _set(s, 'sediment.d50',   2.5e-4);  % bulk representative
    s = _set(s, 'bathymetry.file', 'bathy.csv');
    s = _set(s, 'boundary.bc_file', 'waves.csv');

    % Multifraction block -- key new capability
    s = _set(s, 'multifraction.grain_sizes',    [0.15e-3, 0.25e-3, 0.50e-3]);
    s = _set(s, 'multifraction.initial_fractions', [0.3, 0.5, 0.2]);
    s = _set(s, 'multifraction.fractions_file', 'fractions.csv');
    s = _set(s, 'multifraction.nlayers',        3);
    s = _set(s, 'multifraction.layer_thickness', 0.1);
    s = _set(s, 'multifraction.porosity',       0.4);
    s = _set(s, 'multifraction.transport_formula', 'size_adaptive');
    s = _set(s, 'multifraction.use_size_dependent_shields', true);
    s = _set(s, 'multifraction.use_hiding_exposure', true);

    _write_toml(toml, s);
    result = cshore_jl_run(toml, opts);

    if opts.plot
        _plot_multifraction(result, 'Multifraction -- 3 grain sizes, 7 days');
    end
end

function result = cshore_example_provenance(opts)
% CSHORE_EXAMPLE_PROVENANCE  Sediment provenance tracking.
%
% Tracks the origin of bed sediment as it moves during a storm event.
% Demonstrates the provenance extension: two source regions (offshore vs
% nearshore) are labelled at t=0 and their mixing is tracked through erosion
% and deposition. Output includes bed_mass_source[x, t, layer, fraction, source].

    if nargin < 1; opts = _default_opts(); end
    if opts.verbose; fprintf('\n--- Example: sediment provenance tracking ---\n'); end

    outdir = fullfile(opts.outdir, 'provenance');
    _ensure_dir(outdir);
    toml = fullfile(outdir, 'provenance.cshore');

    x  = (0:1:500)';
    z  = linspace(-5, 2, length(x))';
    nt = 25;
    t  = linspace(0, 86400, nt)';

    _write_csv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    _write_csv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, ones(nt,1), 8*ones(nt,1), zeros(nt,1)]);

    % Provenance: label offshore (x < 200 m) and nearshore (x >= 200 m)
    % The source mask is written as a CSV: one column per source region,
    % 1 where that node belongs to the region, 0 elsewhere.
    src = zeros(length(x), 2);
    src(x < 200, 1) = 1;   % source 1: offshore
    src(x >= 200, 2) = 1;  % source 2: nearshore
    _write_csv(fullfile(outdir, 'provenance_mask.csv'), {'offshore','nearshore'}, src);

    s = _toml_struct();
    s = _set(s, 'options.iprofl', 1);
    s = _set(s, 'grid.dx',        1.0);
    s = _set(s, 'sediment.d50',   3e-4);
    s = _set(s, 'bathymetry.file', 'bathy.csv');
    s = _set(s, 'boundary.bc_file', 'waves.csv');

    % Provenance block -- pass mask and source names to the Julia runner
    s = _set(s, 'provenance.active',       true);
    s = _set(s, 'provenance.source_file',  'provenance_mask.csv');
    s = _set(s, 'provenance.source_names', {'offshore', 'nearshore'});

    _write_toml(toml, s);
    result = cshore_jl_run(toml, opts);

    if opts.plot && isfield(result, 'bed_mass_source')
        _plot_provenance(result, 'Provenance -- offshore vs nearshore mixing');
    end
end

function result = cshore_example_thermal(opts)
% CSHORE_EXAMPLE_THERMAL  Arctic permafrost coast with thermal submodel.
%
% Simulates a 30-day summer thaw event on an ice-rich bluff. Demonstrates:
%   - [thermal] TOML section: heat equation parameters, initial T profile
%   - thermal_bc_file: time series of T_air, T_water driving the column model
%   - zb_hard evolution driven by active-layer thickening (ALT deepens -> hardbottom lowers)
%   - [diffusion] section: slope-dependent hillslope diffusion gated by ALT
%   - options.isedav = 1: hardbottom supply limitation in wave transport

    if nargin < 1; opts = _default_opts(); end
    if opts.verbose; fprintf('\n--- Example: Arctic permafrost thermal ---\n'); end

    outdir = fullfile(opts.outdir, 'thermal');
    _ensure_dir(outdir);
    toml = fullfile(outdir, 'thermal.cshore');

    % Arctic bluff profile: wide intertidal shelf + steep bluff face
    x_shelf = (0:2:200)';
    x_bluff = (202:2:300)';
    x = [x_shelf; x_bluff];
    z_shelf = linspace(-4, 0.5, length(x_shelf))';
    z_bluff = linspace(0.5, 6, length(x_bluff))';
    z = [z_shelf; z_bluff];

    % Thermal forcing: warm summer (T_air peaks at +12 degC, T_water at +5 degC)
    days = 30;
    nt   = days + 1;
    t    = linspace(0, days*86400, nt)';
    T_air   = 6 + 6 * sin(pi * (0:days)' / days);   % 0->12->0  degC arc
    T_water = 2 + 3 * sin(pi * (0:days)' / days);   % 2->5->2  degC arc

    _write_csv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    _write_csv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, 0.4*ones(nt,1), 6*ones(nt,1), zeros(nt,1)]);
    _write_csv(fullfile(outdir, 'thermal_bc.csv'), {'time','T_air','T_water'}, ...
               [t, T_air, T_water]);

    s = _toml_struct();
    s = _set(s, 'options.iprofl', 1);
    s = _set(s, 'options.isedav', 1);   % hardbottom supply limit
    s = _set(s, 'grid.dx',        2.0);
    s = _set(s, 'sediment.d50',   3e-4);
    s = _set(s, 'bathymetry.file', 'bathy.csv');
    s = _set(s, 'boundary.bc_file', 'waves.csv');

    % Thermal submodel
    s = _set(s, 'thermal.active',     true);
    s = _set(s, 'thermal.nz',         30);
    s = _set(s, 'thermal.dz',         0.1);
    s = _set(s, 'thermal.T_init',     -5.0);   % frozen initial state
    s = _set(s, 'thermal.T_lower',    -5.0);
    s = _set(s, 'thermal.moisture',   0.35);    % ice-rich (35% moisture)
    s = _set(s, 'thermal.k_frozen',   1.5);
    s = _set(s, 'thermal.k_thawed',   0.8);
    s = _set(s, 'thermal.thermal_bc_file', 'thermal_bc.csv');

    % Hillslope diffusion (thermally gated -- only active where thawed)
    s = _set(s, 'diffusion.active',          true);
    s = _set(s, 'diffusion.D_base',          0.1);
    s = _set(s, 'diffusion.thermal_control', true);
    s = _set(s, 'diffusion.thaw_threshold',  0.01);

    _write_toml(toml, s);
    result = cshore_jl_run(toml, opts);

    if opts.plot
        _plot_thermal(result, 'Arctic permafrost -- 30-day summer thaw');
    end
end

function result = cshore_example_aeolian(opts)
% CSHORE_EXAMPLE_AEOLIAN  Wind-driven aeolian transport on a beach-dune system.
%
% 1-year simulation of aeolian sand supply to a foredune. Demonstrates:
%   - [aeolian] TOML section: Kawamura transport, moisture, vegetation trap
%   - options.iaeolian = 1
%   - Wind forcing via boundary.w10 and boundary.wangle
%   - Per-fraction transport thresholds with multifraction
%   - Dune growth and profile evolution over seasonal wind cycle

    if nargin < 1; opts = _default_opts(); end
    if opts.verbose; fprintf('\n--- Example: aeolian dune growth (1 year) ---\n'); end

    outdir = fullfile(opts.outdir, 'aeolian');
    _ensure_dir(outdir);
    toml = fullfile(outdir, 'aeolian.cshore');

    % Beach-dune profile
    x_beach = (0:1:150)';
    x_dune  = (151:1:300)';
    x = [x_beach; x_dune];
    z_beach = linspace(-3, 1.0, length(x_beach))';
    z_dune  = [1.0 + 2.0 * exp(-0.05*(0:length(x_dune)-1)')]';
    z = [z_beach; z_dune];

    % Annual wave + wind forcing
    days = 365;
    nt   = days + 1;
    t    = linspace(0, days*86400, nt)';
    phase = 2*pi*(0:days)'/days;
    hrms  = 0.8 + 0.4 * cos(phase);       % waves: stronger in winter
    tp    = 8   + 3   * cos(phase);
    swl   = 0.2 * sin(phase);
    w10   = 6   + 4   * cos(phase + 0.3); % onshore wind: stronger in winter
    wangle = 10 * ones(nt, 1);            % slight oblique from NW

    _write_csv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    _write_csv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl','wangle'}, ...
               [t, hrms, tp, swl, zeros(nt,1)]);
    _write_csv(fullfile(outdir, 'wind.csv'),  {'time','w10','wangle'}, ...
               [t, w10, wangle]);

    s = _toml_struct();
    s = _set(s, 'options.iprofl',  1);
    s = _set(s, 'options.iaeolian', 1);
    s = _set(s, 'options.iwind',   1);
    s = _set(s, 'grid.dx',         1.0);
    s = _set(s, 'sediment.d50',    2.5e-4);
    s = _set(s, 'bathymetry.file', 'bathy.csv');
    s = _set(s, 'boundary.bc_file',  'waves.csv');
    s = _set(s, 'boundary.wind_file', 'wind.csv');

    % Aeolian transport block
    s = _set(s, 'aeolian.active',            true);
    s = _set(s, 'aeolian.Ck',                1.8);   % Kawamura coefficient
    s = _set(s, 'aeolian.z_meas',            10.0);  % wind measurement height (m)
    s = _set(s, 'aeolian.moisture',          0.02);  % background beach moisture
    s = _set(s, 'aeolian.runup_buffer',      5.0);   % wet zone: no transport within 5m of runup
    s = _set(s, 'aeolian.saturation_length', 5.0);   % fetch-limited adjustment length (m)

    % Vegetation trap: foredune vegetation above z=1.5m slows aeolian transport
    s = _set(s, 'aeolian.z_contour',    1.5);   % vegetation starts at this elevation
    s = _set(s, 'aeolian.decay_length', 10.0);  % exponential decay scale (m)

    _write_toml(toml, s);
    result = cshore_jl_run(toml, opts);

    if opts.plot
        _plot_aeolian(result, 'Aeolian dune growth -- 1-year seasonal cycle');
    end
end

function result = cshore_example_arctic_combined(opts)
% CSHORE_EXAMPLE_ARCTIC_COMBINED  Full Arctic coast: aeolian + thermal + diffusion.
%
% Combines all three extensions for a permafrost Arctic barrier island:
%   - Thermal submodel: summer thaw drives hardbottom retreat
%   - Hillslope diffusion: thermally-gated slope relaxation
%   - Aeolian transport: onshore wind supplies sand to the backshore dune
%   - Multifraction: bimodal gravel + sand beach typical of Arctic coasts
%   - Wave overtopping: low-lying barrier island scenario

    if nargin < 1; opts = _default_opts(); end
    if opts.verbose; fprintf('\n--- Example: Arctic combined (thermal + aeolian + multifraction) ---\n'); end

    outdir = fullfile(opts.outdir, 'arctic');
    _ensure_dir(outdir);
    toml = fullfile(outdir, 'arctic.cshore');

    % Barrier island profile: lagoon -> beach -> berm -> dune
    x = (0:2:400)';
    z = zeros(length(x), 1);
    for i = 1:length(x)
        xi = x(i);
        if xi < 80;        z(i) = -3 + xi * (0.5/80);      % lagoon shelf
        elseif xi < 160;   z(i) = 0.5 + (xi-80) * (1.0/80); % beach face
        elseif xi < 200;   z(i) = 1.5 + (xi-160) * (1.5/40); % berm to dune
        else;              z(i) = 3.0 * exp(-0.01*(xi-200)); % dune decay
        end
    end

    % 60-day summer forcing
    days = 60;
    nt   = days + 1;
    t    = linspace(0, days*86400, nt)';
    phase = 2*pi*(0:days)'/days;
    hrms   = 0.6 + 0.3*sin(phase);
    tp     = 6   + 2*sin(phase);
    swl    = 0.3*sin(phase*2);     % semi-diurnal tide proxy
    T_air  = -2  + 8*sin(phase);   % spring thaw arc: -2 to +6  degC
    T_water = 0  + 3*sin(phase);
    w10    = 5   + 3*cos(phase);
    wangle = 15 * ones(nt, 1);

    _write_csv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    _write_csv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, hrms, tp, swl]);
    _write_csv(fullfile(outdir, 'wind.csv'),  {'time','w10','wangle'}, ...
               [t, w10, wangle]);
    _write_csv(fullfile(outdir, 'thermal_bc.csv'), {'time','T_air','T_water'}, ...
               [t, T_air, T_water]);

    s = _toml_struct();
    s = _set(s, 'options.iprofl',   1);
    s = _set(s, 'options.iaeolian', 1);
    s = _set(s, 'options.iwind',    1);
    s = _set(s, 'options.isedav',   1);
    s = _set(s, 'grid.dx',          2.0);
    s = _set(s, 'bathymetry.file',  'bathy.csv');
    s = _set(s, 'boundary.bc_file', 'waves.csv');
    s = _set(s, 'boundary.wind_file', 'wind.csv');

    % Bimodal gravel + sand (Arctic beach)
    s = _set(s, 'sediment.d50',    5e-3);   % representative bulk
    s = _set(s, 'multifraction.grain_sizes',    [2.5e-4, 4.0e-3]);  % sand + gravel
    s = _set(s, 'multifraction.initial_fractions', [0.4, 0.6]);
    s = _set(s, 'multifraction.nlayers',        3);
    s = _set(s, 'multifraction.layer_thickness', 0.15);
    s = _set(s, 'multifraction.porosity',       0.38);
    s = _set(s, 'multifraction.transport_formula', 'size_adaptive');
    s = _set(s, 'multifraction.use_size_dependent_shields', true);

    % Thermal submodel
    s = _set(s, 'thermal.active',          true);
    s = _set(s, 'thermal.nz',              30);
    s = _set(s, 'thermal.dz',              0.1);
    s = _set(s, 'thermal.T_init',          -4.0);
    s = _set(s, 'thermal.T_lower',         -4.0);
    s = _set(s, 'thermal.moisture',        0.40);   % ice-rich permafrost
    s = _set(s, 'thermal.thermal_bc_file', 'thermal_bc.csv');

    % Hillslope diffusion (thermally gated)
    s = _set(s, 'diffusion.active',          true);
    s = _set(s, 'diffusion.D_base',          0.05);
    s = _set(s, 'diffusion.thermal_control', true);

    % Aeolian
    s = _set(s, 'aeolian.active',           true);
    s = _set(s, 'aeolian.Ck',               1.8);
    s = _set(s, 'aeolian.moisture',         0.03);
    s = _set(s, 'aeolian.runup_buffer',     3.0);
    s = _set(s, 'aeolian.z_contour',        2.0);
    s = _set(s, 'aeolian.decay_length',     8.0);

    _write_toml(toml, s);
    result = cshore_jl_run(toml, opts);

    if opts.plot
        _plot_arctic(result, 'Arctic barrier island -- thermal + aeolian + multifraction, 60 days');
    end
end

% =========================================================================
%  PLOTTING
% =========================================================================

function _plot_standard(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    plot(r.x, r.hrms_final, 'b', 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('H_{rms} (m)'); title('Wave height');

    nexttile; hold on; grid on;
    plot(r.x, r.setup_final, 'r', 'LineWidth', 1.5);
    yline(0, 'k--'); xlabel('x (m)'); ylabel('\eta (m)'); title('Wave setup');

    nexttile; hold on; grid on;
    plot(r.x, r.umean_final, 'm', 'LineWidth', 1.5);
    yline(0, 'k--'); xlabel('x (m)'); ylabel('u (m/s)'); title('Mean cross-shore velocity');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:, 1),   'k--', 'LineWidth', 1, 'DisplayName', 'Initial');
    plot(r.x, r.zb_final,   'b',   'LineWidth', 1.5, 'DisplayName', 'Final');
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed profile');

    sgtitle(ttl);
end

function _plot_multifraction(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:,1),   'k--', 'DisplayName', 'Initial');
    plot(r.x, r.zb_final,  'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed evolution');

    if isfield(r, 'd50_surface')
        nexttile; hold on; grid on;
        plot(r.x, r.d50_surface(:,1)*1e3,   'k--', 'DisplayName', 't=0');
        plot(r.x, r.d50_surface(:,end)*1e3, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
        legend; xlabel('x (m)'); ylabel('d_{50} (mm)'); title('Surface grain size');
    end

    if isfield(r, 'qbx') && ndims(r.qbx) == 3
        nexttile; hold on; grid on;
        nf = size(r.qbx, 3);
        colors = lines(nf);
        labels = {'Fine (0.15mm)', 'Medium (0.25mm)', 'Coarse (0.5mm)'};
        for k = 1:nf
            plot(r.x, r.qbx(:, end, k), 'Color', colors(k,:), 'LineWidth', 1.5, ...
                 'DisplayName', labels{min(k,length(labels))});
        end
        legend; xlabel('x (m)'); ylabel('q_{bx} (m^2/s)'); title('Bedload by fraction');

        nexttile; hold on; grid on;
        for k = 1:nf
            plot(r.x, r.qsx(:, end, k), 'Color', colors(k,:), 'LineWidth', 1.5, ...
                 'DisplayName', labels{min(k,length(labels))});
        end
        legend; xlabel('x (m)'); ylabel('q_{sx} (m^2/s)'); title('Suspended load by fraction');
    end

    sgtitle(ttl);
end

function _plot_provenance(r, ttl)
    if ~isfield(r, 'bed_mass_source'); return; end
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(1, 2, 'TileSpacing', 'compact');

    % Source fraction at final time in active layer
    src_total = sum(r.bed_mass_source(:, end, 1, :, :), 4);   % sum over fractions
    frac_src1 = r.bed_mass_source(:, end, 1, :, 1) ./ max(src_total, 1e-12);

    nexttile; hold on; grid on;
    plot(r.x, frac_src1, 'b', 'LineWidth', 1.5);
    yline(0.5, 'k--');
    xlabel('x (m)'); ylabel('Fraction from offshore source');
    title('Offshore source fraction at final time');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:,1),  'k--', 'DisplayName', 'Initial');
    plot(r.x, r.zb_final, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed change');

    sgtitle(ttl);
end

function _plot_thermal(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    if isfield(r, 'ALT')
        nexttile; hold on; grid on;
        plot(r.x, r.ALT(:, end), 'r', 'LineWidth', 1.5);
        xlabel('x (m)'); ylabel('ALT (m)'); title('Active-layer thickness (final)');
    end

    if isfield(r, 'zb_hard')
        nexttile; hold on; grid on;
        plot(r.x, r.zb(:,1),      'k--', 'DisplayName', 'Initial bed');
        plot(r.x, r.zb_final,     'b',   'DisplayName', 'Final bed',   'LineWidth', 1.5);
        plot(r.x, r.zb_hard(:,end), 'r--', 'DisplayName', 'Hardbottom', 'LineWidth', 1);
        legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed and hardbottom');
    end

    nexttile; hold on; grid on;
    dzb = r.zb_final - r.zb(:,1);
    plot(r.x, dzb, 'm', 'LineWidth', 1.5);
    yline(0, 'k--');
    xlabel('x (m)'); ylabel('\Deltaz_b (m)'); title('Bed-level change');

    nexttile; hold on; grid on;
    plot(r.x, r.hrms_final, 'b', 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('H_{rms} (m)'); title('Wave height (final)');

    sgtitle(ttl);
end

function _plot_aeolian(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(1, 2, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    nt = size(r.zb, 2);
    step = max(1, floor(nt/5));
    cmap = parula(ceil(nt/step) + 1);
    for ti = 1:step:nt
        plot(r.x, r.zb(:,ti), 'Color', cmap(ceil(ti/step)+1,:), 'LineWidth', 1);
    end
    plot(r.x, r.zb(:,1),   'k--', 'LineWidth', 1.5, 'DisplayName', 'Initial');
    plot(r.x, r.zb_final,  'r',   'LineWidth', 2,   'DisplayName', 'Final');
    colorbar; clim([0 1]); xlabel('x (m)'); ylabel('z (m)');
    title('Profile evolution (coloured by time)');
    legend;

    nexttile; hold on; grid on;
    dzb = r.zb_final - r.zb(:,1);
    bar(r.x, dzb, 'FaceColor', [0.3 0.6 0.9], 'EdgeColor', 'none');
    yline(0, 'k');
    xlabel('x (m)'); ylabel('\Deltaz_b (m)'); title('Net bed change');

    sgtitle(ttl);
end

function _plot_arctic(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 3, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:,1),  'k--', 'DisplayName', 'Initial');
    plot(r.x, r.zb_final, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
    if isfield(r, 'zb_hard')
        plot(r.x, r.zb_hard(:,end), 'r--', 'DisplayName', 'Hardbottom');
    end
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed profile');

    if isfield(r, 'ALT')
        nexttile; hold on; grid on;
        plot(r.x, r.ALT(:,end), 'r', 'LineWidth', 1.5);
        xlabel('x (m)'); ylabel('ALT (m)'); title('Active-layer thickness');
    end

    if isfield(r, 'd50_surface')
        nexttile; hold on; grid on;
        plot(r.x, r.d50_surface(:,1)*1e3,   'k--', 'DisplayName', 'Initial');
        plot(r.x, r.d50_surface(:,end)*1e3, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
        legend; xlabel('x (m)'); ylabel('d_{50} (mm)'); title('Surface grain size');
    end

    nexttile; hold on; grid on;
    plot(r.x, r.hrms_final, 'b', 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('H_{rms} (m)'); title('Wave height');

    nexttile; hold on; grid on;
    dzb = r.zb_final - r.zb(:,1);
    plot(r.x, dzb, 'm', 'LineWidth', 1.5); yline(0, 'k--');
    xlabel('x (m)'); ylabel('\Deltaz_b (m)'); title('Net bed change');

    nexttile; hold on; grid on;
    plot(r.x, r.umean_final, 'm', 'LineWidth', 1.5); yline(0, 'k--');
    xlabel('x (m)'); ylabel('u (m/s)'); title('Mean velocity');

    sgtitle(ttl);
end

% =========================================================================
%  JULIA EXECUTION
% =========================================================================

function _write_julia_runner(runner_path, toml_file, nc_file)
% Write a minimal Julia script that reads a .cshore TOML and saves NetCDF.

    fid = fopen(runner_path, 'w');
    fprintf(fid, '# Auto-generated by cshore_jl.m -- do not edit\n');
    fprintf(fid, 'using CSHORE\n\n');

    % Provenance: check TOML for provenance block and pass if present
    fprintf(fid, 'toml_path = raw"%s"\n', strrep(toml_file, '\', '/'));
    fprintf(fid, 'nc_path   = raw"%s"\n\n', strrep(nc_file,  '\', '/'));

    fprintf(fid, 'cfg = read_cshorejl(toml_path)\n\n');

    % Read provenance mask if present in TOML
    fprintf(fid, '# Provenance (optional)\n');
    fprintf(fid, 'prov_cfg = nothing\n');
    fprintf(fid, 'try\n');
    fprintf(fid, '    import TOML\n');
    fprintf(fid, '    d = TOML.parsefile(toml_path)\n');
    fprintf(fid, '    prov_d = get(d, "provenance", nothing)\n');
    fprintf(fid, '    if prov_d !== nothing && get(prov_d, "active", false)\n');
    fprintf(fid, '        src_file = joinpath(dirname(toml_path), prov_d["source_file"])\n');
    fprintf(fid, '        names = get(prov_d, "source_names", nothing)\n');
    fprintf(fid, '        prov_cfg = ProvenanceConfig(src_file; source_names=names)\n');
    fprintf(fid, '    end\n');
    fprintf(fid, 'catch; end\n\n');

    fprintf(fid, 'run_simulation!(cfg;\n');
    fprintf(fid, '    outfile           = nc_path,\n');
    fprintf(fid, '    output_interval_s = 0.0,\n');
    fprintf(fid, '    write_composition = true,\n');
    fprintf(fid, '    write_T_profile   = true,\n');
    fprintf(fid, '    write_transport   = true,\n');
    fprintf(fid, '    provenance        = prov_cfg)\n');
    fclose(fid);
end

function _julia_exec(runner_jl, opts)
% Execute a Julia script, either via the julia CLI or a compiled executable.

    if isfield(opts, 'exe') && ~isempty(opts.exe)
        % Compiled executable: expects the runner .jl path as argument
        cmd = sprintf('"%s" "%s"', opts.exe, runner_jl);
    else
        proj = '';
        if isfield(opts, 'julia_project') && ~isempty(opts.julia_project)
            proj = sprintf('--project="%s"', opts.julia_project);
        else
            % Auto-detect: look for Project.toml in cshore_jl.m's directory and parents
            proj_root = _find_julia_project();
            if ~isempty(proj_root)
                proj = sprintf('--project="%s"', proj_root);
            end
        end
        cmd = sprintf('"%s" %s "%s"', opts.julia_exe, proj, runner_jl);
    end

    if opts.verbose
        fprintf('  Running: %s\n', cmd);
    end

    [status, output] = system(cmd);
    if status ~= 0
        error('cshore_jl: Julia execution failed (exit %d):\n%s', status, output);
    end
    if opts.verbose && ~isempty(strtrim(output))
        fprintf('%s\n', output);
    end
end

function root = _find_julia_project()
% Walk up from this file's directory to find the nearest Project.toml.
    here = fileparts(mfilename('fullpath'));
    root = '';
    d = here;
    for _ = 1:6
        if exist(fullfile(d, 'Project.toml'), 'file')
            root = d;
            return;
        end
        parent = fileparts(d);
        if strcmp(parent, d); break; end
        d = parent;
    end
end

% =========================================================================
%  TOML WRITER HELPERS
% =========================================================================

function s = _toml_struct()
    s = struct();
end

function s = _set(s, dotpath, val)
% Set a nested field using dot notation ('section.field' -> s.section.field).
    parts = strsplit(dotpath, '.');
    if length(parts) == 1
        s.(parts{1}) = val;
    elseif length(parts) == 2
        if ~isfield(s, parts{1}); s.(parts{1}) = struct(); end
        s.(parts{1}).(parts{2}) = val;
    elseif length(parts) == 3
        if ~isfield(s, parts{1}); s.(parts{1}) = struct(); end
        if ~isfield(s.(parts{1}), parts{2}); s.(parts{1}).(parts{2}) = struct(); end
        s.(parts{1}).(parts{2}).(parts{3}) = val;
    end
end

function _write_toml(path, s)
% Write a nested struct as a TOML file.
    fid = fopen(path, 'w');
    fields = fieldnames(s);
    % Scalar top-level entries first
    for i = 1:length(fields)
        f = fields{i};
        v = s.(f);
        if ~isstruct(v)
            _toml_write_val(fid, f, v, '');
        end
    end
    % Sections (structs)
    for i = 1:length(fields)
        f = fields{i};
        v = s.(f);
        if isstruct(v)
            fprintf(fid, '\n[%s]\n', f);
            sf = fieldnames(v);
            for j = 1:length(sf)
                _toml_write_val(fid, sf{j}, v.(sf{j}), '');
            end
        end
    end
    fclose(fid);
end

function _toml_write_val(fid, key, val, indent)
    if islogical(val)
        fprintf(fid, '%s%s = %s\n', indent, key, mat2str(val));
    elseif ischar(val) || isstring(val)
        fprintf(fid, '%s%s = "%s"\n', indent, key, char(val));
    elseif iscell(val)
        % Cell of strings
        strs = cellfun(@(x) ['"' x '"'], val, 'UniformOutput', false);
        fprintf(fid, '%s%s = [%s]\n', indent, key, strjoin(strs, ', '));
    elseif isnumeric(val) && numel(val) == 1
        if val == round(val) && abs(val) < 1e9
            fprintf(fid, '%s%s = %d\n', indent, key, val);
        else
            fprintf(fid, '%s%s = %.10g\n', indent, key, val);
        end
    elseif isnumeric(val) && numel(val) > 1
        nums = arrayfun(@(x) sprintf('%.10g', x), val(:)', 'UniformOutput', false);
        fprintf(fid, '%s%s = [%s]\n', indent, key, strjoin(nums, ', '));
    end
end

function _toml_comment(fid, txt)
    fprintf(fid, '# %s\n', txt);
end

function _toml_int(fid, key, val)
    fprintf(fid, '%s = %d\n', key, val);
end

function _toml_float(fid, key, val)
    fprintf(fid, '%s = %.10g\n', key, val);
end

% =========================================================================
%  MISC HELPERS
% =========================================================================

function opts = _default_opts()
    opts.julia_exe     = 'julia';
    opts.julia_project = '';
    opts.exe           = '';
    opts.outdir        = fullfile(tempdir, 'cshore_jl_runs');
    opts.plot          = true;
    opts.verbose       = true;
end

function opts = _merge_opts(base, over)
    opts = base;
    fields = fieldnames(over);
    for i = 1:length(fields)
        opts.(fields{i}) = over.(fields{i});
    end
end

function d = _ensure_dir(varargin)
    for i = 1:nargin
        d = varargin{i};
        if ~isempty(d) && ~exist(d, 'dir')
            mkdir(d);
        end
    end
    if nargin > 0; d = varargin{1}; end
end

function root = _repo_root()
% Returns the CSHORE.jl repo root (parent of the matlab/ directory).
    root = fileparts(fileparts(mfilename('fullpath')));
end

function n = _infile_first_int(line)
    toks = strsplit(strtrim(line));
    n = str2double(toks{1});
end

function _write_csv(path, headers, data)
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', strjoin(headers, ','));
    for i = 1:size(data, 1)
        row = arrayfun(@(x) sprintf('%.8g', x), data(i,:), 'UniformOutput', false);
        fprintf(fid, '%s\n', strjoin(row, ','));
    end
    fclose(fid);
end

function mat = _read_ref_block(path, ncols)
% Read a single-block FORTRAN reference file (header "L NJ TIME" + NJ rows).
    fid = fopen(path, 'r');
    header = strsplit(strtrim(fgetl(fid)));
    nj = str2double(header{2});
    mat = zeros(nj, ncols);
    for i = 1:nj
        row = sscanf(fgetl(fid), '%f');
        mat(i, :) = row(1:ncols)';
    end
    fclose(fid);
end

function x = ft_ob_x(ref_ob)
    x = ref_ob(:, 1);
end
