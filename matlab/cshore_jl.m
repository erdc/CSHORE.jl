function cshorejl(varargin)
% CSHOREJL  MATLAB interface to CSHORE.jl.
%
% Converts FORTRAN .infile format to CSHORE.jl native TOML, drives the Julia
% model (directly via the Julia CLI or via a compiled executable), reads
% NetCDF output, and provides ready-made example configurations for all
% extended physics.
%
% QUICK START
%   cshorejl('demo')                    % run all built-in examples
%   cshorejl('benchmark')               % run ERDC USACE testbed
%   cshorejl('aeolian')                 % Pacific NW beach-dune, aeolian exchange
%   cshorejl('sandbars')                % Oysterville intertidal bar welding
%   cshorejl('thermal', opts)           % Kugluktuk Arctic summer thaw (real data)
%   cshorejl('longterm', opts)          % Tuktoyaktuk 1-year hindcast (real data)
%   cshorejl('nourishment')             % FRF Duck beach nourishment response
%   cshorejl('bluff', opts)             % Kugluktuk permafrost bluff, multifraction
%   cshorejl('revetment', opts)         % NRC Lab armor-stone, Froude-scaled
%   cshorejl('convert', 'mycase/infile')% convert a FORTRAN infile to .cshore
%
% FIELD-DATA DEMOS (set real-data directories in opts)
%   opts.kugluktuk_dir   = '/path/to/Canada/Kugluktuk';   % thermal + bluff
%   opts.tuktoyaktuk_dir = '/path/to/Canada/Tuktoyaktuk'; % longterm
%   opts.nrclab_dir      = '/path/to/Canada/NRC Lab';     % revetment
%   All demos fall back to synthetic profiles if directories are not set.
%
% FUNCTION REFERENCE (also callable as standalone functions at bottom of file)
%   cshorejlrun(tomlfile, opts)         run a .cshore TOML configuration
%   cshoreinfiletotoml(infile, toml)    convert FORTRAN infile -> TOML
%   cshorereadnc(ncfile)                read NetCDF output -> struct
%   cshorebenchmarkerdc(opts)           run ERDC testbed benchmark suite
%   cshoredemo_aeolian(opts)            Pacific NW beach-dune, aeolian+wave exchange
%   cshoredemo_sandbars(opts)           intertidal bar welding (Oysterville)
%   cshoredemo_thermal(opts)            Kugluktuk Arctic summer thaw
%   cshoredemo_longterm(opts)           Tuktoyaktuk 1-year hindcast vs survey
%   cshoredemo_nourishment(opts)        FRF Duck nourishment storm response
%   cshoredemo_bluff(opts)              Kugluktuk permafrost bluff, multifraction
%   cshoredemo_revetment(opts)          NRC Lab armor-stone, Froude-scaled
%   cshoredemo_multifracbluff(opts)     hypothetical Arctic 5-fraction tundra-bluff
%   cshoreexamplestandard(opts)         standard single-fraction run
%   cshoreexamplemultifraction(opts)    multi-grain-size run with sorting
%   cshoreexampleprovenance(opts)       sediment provenance tracking
%   cshoreexamplethermal(opts)          synthetic permafrost / Arctic coast
%   cshoreexampleaeolian(opts)          synthetic wind-driven aeolian transport
%   cshoreexamplearcticcombined(opts)   aeolian + thermal + diffusion
%
% OPTIONS STRUCT (pass as last argument to any function)
%   opts.juliaexe        path to julia binary        (default: 'julia')
%   opts.juliaproject    --project= path             (default: auto-detect)
%   opts.exe             path to compiled executable (overrides juliaexe)
%   opts.outdir          output directory            (default: tempdir)
%   opts.kugluktuk_dir   Kugluktuk data directory   (default: '', synthetic fallback)
%   opts.tuktoyaktuk_dir Tuktoyaktuk data directory (default: '', synthetic fallback)
%   opts.nrclab_dir      NRC Lab data directory     (default: '', synthetic fallback)
%   opts.plot            true/false show plots       (default: true)
%   opts.verbose         true/false print progress   (default: true)
%
% REQUIREMENTS
%   - Julia >= 1.9 with CSHORE.jl installed, or a compiled CSHORE.jl executable
%   - MATLAB netcdf functions (built-in since R2012b)
%
% See also: cshorejlrun, cshoreinfiletotoml, cshorereadnc

    if nargin == 0
        mode = 'demo';
    else
        mode = varargin{1};
    end
    extra = varargin(2:end);

    opts = defaultopts();
    if ~isempty(extra) && isstruct(extra{end})
        opts = mergeopts(opts, extra{end});
        extra = extra(1:end-1);
    end

    switch lower(mode)
        case 'demo'
            fprintf('\n=== CSHORE.jl MATLAB interface -- running all examples ===\n\n');
            cshoreexamplestandard(opts);
            cshoreexamplemultifraction(opts);
            cshoreexampleprovenance(opts);
            cshoreexamplethermal(opts);
            cshoreexampleaeolian(opts);
            cshoreexamplearcticcombined(opts);

        case 'benchmark'
            cshorebenchmarkerdc(opts);

        case 'aeolian'
            cshoredemo_aeolian(opts);

        case 'sandbars'
            cshoredemo_sandbars(opts);

        case 'thermal'
            cshoredemo_thermal(opts);

        case 'longterm'
            cshoredemo_longterm(opts);

        case 'nourishment'
            cshoredemo_nourishment(opts);

        case 'bluff'
            cshoredemo_bluff(opts);

        case 'revetment'
            cshoredemo_revetment(opts);

        case 'multifracbluff'
            cshoredemo_multifracbluff(opts);

        case 'convert'
            if isempty(extra)
                error('cshorejl: convert requires an infile path argument');
            end
            infile = extra{1};
            [dir, base] = fileparts(infile);
            tomlout = fullfile(dir, [base '.cshore']);
            cshoreinfiletotoml(infile, tomlout, opts);

        case 'run'
            if isempty(extra)
                error('cshorejl: run requires a .cshore file path argument');
            end
            cshorejlrun(extra{1}, opts);

        otherwise
            error('cshorejl: unknown mode ''%s''. Use aeolian|sandbars|thermal|longterm|nourishment|bluff|revetment|multifracbluff|benchmark|demo|convert|run.', mode);
    end
end

% =========================================================================
%  CORE RUNNER
% =========================================================================

function result = cshorejlrun(tomlfile, opts)
% CSHOREJLRUN  Run a .cshore TOML file through CSHORE.jl.
%
%   result = cshorejlrun(tomlfile)
%   result = cshorejlrun(tomlfile, opts)
%
%   Returns a struct with fields from the NetCDF output (x, time, zb, hrms,
%   h, wsetup, umean, etc.) plus the path to the raw .nc file.
%
%   The output NetCDF is written to the same directory as tomlfile unless
%   opts.outdir is set.

    if nargin < 2; opts = defaultopts(); end

    [tomldir, tomlbase] = fileparts(tomlfile);
    if isempty(tomldir); tomldir = pwd; end
    outdir = ensuredir(opts.outdir, tomldir);
    ncfile = fullfile(outdir, [tomlbase 'out.nc']);

    % Write the Julia runner script that reads the TOML and saves NetCDF
    runnerjl = fullfile(outdir, [tomlbase 'runner.jl']);
    writejuliarunner(runnerjl, tomlfile, ncfile);

    % Execute
    juliaexec(runnerjl, opts);

    % Read output
    if ~exist(ncfile, 'file')
        error('cshorejlrun: expected output file not found: %s', ncfile);
    end
    result = cshorereadnc(ncfile);
    result.ncfile  = ncfile;
    result.tomlfile = tomlfile;

    if opts.verbose
        fprintf('  -> output: %s\n', ncfile);
    end
end

% =========================================================================
%  INFILE -> TOML CONVERTER
% =========================================================================

function tomlpath = cshoreinfiletotoml(infilepath, tomlpath, opts)
% CSHOREINFILETOTOML  Convert a FORTRAN CSHORE .infile to .cshore TOML.
%
%   tomlpath = cshoreinfiletotoml(infilepath)
%   tomlpath = cshoreinfiletotoml(infilepath, tomlpath)
%   tomlpath = cshoreinfiletotoml(infilepath, tomlpath, opts)
%
%   Parses the FORTRAN free-format infile (the same format accepted by
%   CSHOREUSACE) and writes an equivalent .cshore TOML file that CSHORE.jl
%   can read with readcshorejl().
%
%   Companion CSV files (bathy.csv, waves.csv) are written alongside the TOML.

    if nargin < 2 || isempty(tomlpath)
        [d, b] = fileparts(infilepath);
        tomlpath = fullfile(d, [b '.cshore']);
    end
    if nargin < 3; opts = defaultopts(); end

    if opts.verbose
        fprintf('Converting infile: %s\n  -> %s\n', infilepath, tomlpath);
    end

    p = parseinfile(infilepath);
    outdir = fileparts(tomlpath);
    if isempty(outdir); outdir = pwd; end

    % Write companion CSV files
    bathycsv = fullfile(outdir, 'bathy.csv');
    bccsv    = fullfile(outdir, 'waves.csv');
    writebathycsv(bathycsv, p);
    writebccsv(bccsv, p);

    % Write TOML
    fid = fopen(tomlpath, 'w');
    tomlcomment(fid, sprintf('Generated from: %s', infilepath));
    tomlcomment(fid, sprintf('Converted by cshorejl on %s', datestr(now)));
    fprintf(fid, '\n');

    % [options]
    fprintf(fid, '[options]\n');
    tomlint(fid, 'iprofl',   p.iprofl);
    tomlint(fid, 'iangle',   p.iangle);
    tomlint(fid, 'iroll',    p.iroll);
    tomlint(fid, 'iover',    p.iover);
    tomlint(fid, 'ilab',     p.ilab);
    tomlint(fid, 'iveg',     p.iveg);
    tomlint(fid, 'iperm',    p.iperm);
    tomlint(fid, 'iwind',    p.iwind);
    tomlint(fid, 'iwcint',   p.iwcint);
    tomlint(fid, 'itide',    p.itide);
    tomlint(fid, 'ismooth',  p.ismooth);
    tomlint(fid, 'iasym',    p.iasym);
    if isfield(p, 'iclay') && p.iclay > 0
        tomlint(fid, 'iclay', p.iclay);
    end
    fprintf(fid, '\n');

    % [grid]
    fprintf(fid, '[grid]\n');
    tomlfloat(fid, 'dx', p.dx);
    fprintf(fid, '\n');

    % [bathymetry]
    fprintf(fid, '[bathymetry]\n');
    fprintf(fid, 'file = "bathy.csv"\n');
    if isfield(p, 'fwscalar') && ~isnan(p.fwscalar)
        tomlfloat(fid, 'friction', p.fwscalar);
    end
    fprintf(fid, '\n');

    % [sediment]
    fprintf(fid, '[sediment]\n');
    tomlfloat(fid, 'd50',      p.d50);
    tomlfloat(fid, 'sg',       p.sg);
    tomlfloat(fid, 'porosity', p.sporo);
    tomlfloat(fid, 'shield',   p.shield);
    if isfield(p, 'tanphi') && ~isnan(p.tanphi)
        tomlfloat(fid, 'tanphi', p.tanphi);
    end
    if isfield(p, 'blp') && ~isnan(p.blp)
        tomlfloat(fid, 'blp', p.blp);
    end
    fprintf(fid, '\n');

    % [boundary]
    fprintf(fid, '[boundary]\n');
    fprintf(fid, 'bc_file = "waves.csv"\n');
    fprintf(fid, '\n');

    % [overtopping] if present
    if p.iover == 1 && isfield(p, 'rwh') && ~isnan(p.rwh)
        fprintf(fid, '[overtopping]\n');
        tomlfloat(fid, 'rcrest', p.rwh);
        fprintf(fid, '\n');
    end

    % Gamma / breaking
    tomlfloat(fid, 'gamma', p.gamma);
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

function p = parseinfile(path)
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
    alltext = strjoin(lines, '\n');
    iserdc = contains(alltext, '-->');

    % Strip annotations and build flat token list with line sentinels
    % (mirrors the Julia InfileTokens logic)
    nlinesheader = infilefirstint(lines{1});
    bodystart = 2 + nlinesheader;
    tokens = {};  % cell array of strings; '\n' marks line boundaries
    for i = bodystart:length(lines)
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
    function skipline()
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
    p.fwscalar = NaN;

    for i = 1:nb
        p.x(i) = nextf();
        p.z(i) = nextf();
        if i == 1 || iserdc
            % FORTRAN reads fw on each row for ERDC files; on row 1 only for others
            % (remaining rows are read in a separate loop). Mirror record-advancing logic.
            p.fw(i) = nextf();
            skipline();   % discard any remaining tokens on this record
        end
    end

    % Non-ERDC: fw for rows 2..nb read in a second pass
    if ~iserdc && nb > 1
        for i = 2:nb
            p.fw(i) = nextf();
        end
    end

    % Scalar friction estimate (median of non-zero values)
    fwvals = p.fw(p.fw > 0);
    if ~isempty(fwvals)
        p.fwscalar = median(fwvals);
    end

    % -- Clay / dike layers (if present) ----------------------------------
    p.iclay = 0;
    % (Additional optional blocks for ICLAY, vegetation, etc. are omitted;
    %  the TOML converter will use defaults for features not in the infile.)
end

% =========================================================================
%  CSV WRITERS
% =========================================================================

function writebathycsv(path, p)
    fid = fopen(path, 'w');
    fprintf(fid, 'x,z,friction\n');
    for i = 1:length(p.x)
        fprintf(fid, '%.4f,%.4f,%.6f\n', p.x(i), p.z(i), p.fw(i));
    end
    fclose(fid);
end

function writebccsv(path, p)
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

function s = cshorereadnc(ncfile)
% CSHOREREADNC  Read CSHORE.jl NetCDF output into a MATLAB struct.
%
%   s = cshorereadnc('output.nc')
%
%   Fields always present:
%     s.x               cross-shore coordinate (m)            [nx]
%     s.time            simulation time (s)                   [nt]
%     s.zb              bed elevation (m)                     [nx x nt]
%     s.hrms            RMS wave height (m)                   [nx x nt]
%     s.h               water depth (m)                       [nx x nt]
%     s.wsetup          wave setup (m)                        [nx x nt]
%     s.umean           mean cross-shore velocity (m/s)       [nx x nt]
%     s.ustd            RMS orbital velocity (m/s)            [nx x nt]
%     s.qbreak          wave breaking probability             [nx x nt]
%     s.qtotal          total volumetric transport (m^2/s)    [nx x nt]
%     s.runupx          runup / swash-limit x position (m)   [nt]
%     s.runupz          runup elevation = TWL (m)             [nt]
%     s.overtoppingflux mean overtopping flux at crest (m^2/s) [nt]
%
%   Additional fields if present in file:
%     s.qbx         per-fraction bedload (m^2/s)             [nx x nt x nf]
%     s.qsx         per-fraction suspended load (m^2/s)      [nx x nt x nf]
%     s.bedmass     bed layer mass (kg/m^2)        [nx x nlayers x nf x nt]
%     s.d50surface  surface median grain size (m)            [nx x nt]
%     s.ALT         active-layer thickness (m)               [nx x nt]
%     s.zbhard      hardbottom elevation (m)                 [nx x nt]

    % NetCDF variable names as written by Julia (underscores retained).
    % Fields in the returned struct use the same name with underscores
    % stripped so legacy code (r.d50surface, r.zbhard, r.bedmass, …) works.
    %
    % Scalar time-series (no x dim) — field names after underscore stripping:
    %   runup_x          → s.runupx         (m)  cross-shore position of swash limit
    %   runup_z          → s.runupz         (m)  elevation = TWL at swash limit
    %   overtopping_flux → s.overtoppingflux (m²/s)  qotf at crest; 0 if iover=0
    vars_scalar = {'runup_x', 'runup_z', 'overtopping_flux'};
    vars1d = {'x', 'time'};
    vars2d = {'zb', 'hrms', 'h', 'wsetup', 'sigma', 'umean', 'ustd', ...
               'qbreak', 'qtotal', ...
               'hrms_ig', ...                   % IG wave height → field hrmsig
               'd50_surface', 'd50_bulk', ...   % Julia writes with underscore
               'ALT', ...
               'zb_hard', ...                   % → field zbhard
               'T_surface'};                    % → field Tsurface
    varsnd = {'qbx', 'qsx', 'qby', 'qsy', ...
               'bed_mass', ...                  % → field bedmass   [nx,nlayer,nfrac,nt]
               'bed_mass_source', ...           % → field bedmasssource [nx,nfrac,nsrc,nt]
               'T_profile'};                    % → field Tprofile

    s = struct();
    info = ncinfo(ncfile);
    varnames = {info.Variables.Name};

    for v = vars_scalar
        vn = v{1};
        fn = strrep(vn, '_', '');
        if ismember(vn, varnames)
            s.(fn) = double(ncread(ncfile, vn));
        end
    end
    for v = vars1d
        vn = v{1};
        fn = strrep(vn, '_', '');   % strip underscores for field name
        if ismember(vn, varnames)
            s.(fn) = double(ncread(ncfile, vn));
        end
    end
    for v = vars2d
        vn = v{1};
        fn = strrep(vn, '_', '');
        if ismember(vn, varnames)
            s.(fn) = double(ncread(ncfile, vn));
        end
    end
    for v = varsnd
        vn = v{1};
        fn = strrep(vn, '_', '');
        if ismember(vn, varnames)
            s.(fn) = double(ncread(ncfile, vn));
        end
    end

    % Convenience: final-time-step profiles
    if isfield(s, 'zb') && ~isempty(s.time)
        s.zbfinal   = s.zb(:, end);
        s.hrmsfinal = s.hrms(:, end);
        if isfield(s, 'umean')
            s.umeanfinal = s.umean(:, end);
        end
        if isfield(s, 'wsetup')
            s.setupfinal = s.wsetup(:, end);
        end
    end
end

% =========================================================================
%  BENCHMARK RUNNER -- ERDC USACE TESTBED
% =========================================================================

function results = cshorebenchmarkerdc(opts)
% CSHOREBENCHMARKERDC  Run the 8 ERDC USACE testbed cases.
%
%   results = cshorebenchmarkerdc()
%   results = cshorebenchmarkerdc(opts)
%
%   Reads each case from examples/benchmarks/erdcusace/cases/<slug>/infile,
%   converts to TOML, runs Julia, compares against the pre-computed FORTRAN
%   reference outputs (refOSETUP.txt, refOBPROF.txt, refOXVELO.txt), and
%   prints an RMS comparison table identical to runbenchmarks.jl.
%
%   Returns a struct array with fields: name, rmshrms, rmsdzb, rmsumean,
%   rmssetup, ok.

    if nargin < 1; opts = defaultopts(); end

    if isfield(opts, 'casesdir') && ~isempty(opts.casesdir)
        casesdir = opts.casesdir;
    else
        rroot    = reporoot();
        casesdir = fullfile(rroot, 'examples', 'benchmarks', 'erdc_usace', 'cases');
    end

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

    fprintf('\nERDC USACE testbed -- MATLAB/Julia vs FORTRAN CSHOREUSACE\n');
    fprintf('%s\n', repmat('=', 1, 72));
    fprintf('  %-28s  %8s  %8s  %8s  %8s\n', 'Case', 'Hrms(m)', 'setup(m)', ...
            'dzb(m)', 'umean(m/s)');
    fprintf('  %s\n', repmat('-', 1, 68));

    results = struct('name', {}, 'rmshrms', {}, 'rmssetup', {}, ...
                     'rmsdzb', {}, 'rmsumean', {}, 'ok', {});

    for i = 1:size(cases, 1)
        slug  = cases{i, 1};
        label = cases{i, 2};
        swl   = cases{i, 3};

        casedir  = fullfile(casesdir, slug);
        infile    = fullfile(casedir, 'infile');
        tomlfile = fullfile(casedir, [slug '.cshore']);
        outdir    = fullfile(casedir, 'output');

        r = struct('name', label, 'rmshrms', NaN, 'rmssetup', NaN, ...
                   'rmsdzb', NaN, 'rmsumean', NaN, 'ok', false);

        try
            % Pass infile directly to Julia -- no MATLAB-side parsing needed.
            % Julia's read_infile handles all ERDC/standard format variants.
            if ~exist(outdir, 'dir'); mkdir(outdir); end
            ncfile   = fullfile(outdir, [slug '.nc']);
            runnerjl = fullfile(outdir, [slug '_runner.jl']);
            writejuliarunner_infile(runnerjl, infile, ncfile);
            juliaexec(runnerjl, opts);
            sim = cshorereadnc(ncfile);

            % Load reference outputs
            refos = readrefblock(fullfile(casedir, 'ref_OSETUP.txt'), 4);
            refob = readrefblock(fullfile(casedir, 'ref_OBPROF.txt'), 2);
            refox = readrefblock(fullfile(casedir, 'ref_OXVELO.txt'), 3);

            ftxwave = refos(:, 1);
            fthrms  = sqrt(8) * refos(:, 4);
            ftsetup = refos(:, 2) - swl;
            ftzb    = refob(:, 2);
            ftumean = refox(:, 2);

            % Initial bed: first column of sim output
            zb0 = sim.zb(:, 1);

            % Final time step from sim
            jlhrms  = sim.hrms(:, end);
            jlsetup = sim.wsetup(:, end);
            jlzb    = sim.zb(:, end);
            jlumean = sim.umean(:, end);
            jldzb   = jlzb - zb0;
            ftdzb   = ftzb - interp1(sim.x, zb0, refob(:, 1), 'linear', 'extrap');

            nw = length(ftxwave);
            np = length(refob(:, 1));

            r.rmshrms  = rms(fthrms  - interp1(sim.x, jlhrms,  ftxwave, 'linear', 'extrap'));
            r.rmssetup = rms(ftsetup - interp1(sim.x, jlsetup, ftxwave, 'linear', 'extrap'));
            r.rmsdzb   = rms(ftdzb   - interp1(sim.x, jldzb,   refob(:,1), 'linear', 'extrap'));
            r.rmsumean = rms(ftumean - interp1(sim.x, jlumean, ftxwave, 'linear', 'extrap'));
            r.ok = true;

            fprintf('  %-28s  %8.4f  %8.4f  %8.4f  %8.4f\n', label, ...
                    r.rmshrms, r.rmssetup, r.rmsdzb, r.rmsumean);

            if opts.plot
                plotbenchmarkcase(label, sim, ...
                    refos, refob, refox, swl, ...
                    r.rmshrms, r.rmssetup, r.rmsdzb, r.rmsumean);
            end

        catch ME
            fprintf('  %-28s  FAILED: %s\n', label, ME.message);
        end

        results(end+1) = r; %#ok<AGROW>
    end

    nok = sum([results.ok]);
    fprintf('  %s\n', repmat('-', 1, 68));
    fprintf('  %d/%d cases passed\n\n', nok, length(results));

    if opts.plot && nok > 1
        plotbenchmarksummary(results);
    end
end

% =========================================================================
%  EXAMPLE CONFIGURATIONS
% =========================================================================

function result = cshoreexamplestandard(opts)
% CSHOREEXAMPLESTANDARD  Plain 1-day planar beach run (baseline).
%
% Standard single-fraction morphodynamic run: Hrms=1m, Tp=8s, d50=0.3mm.
% Demonstrates the minimal .cshore TOML and baseline wave+sediment physics.

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Example: standard planar beach ---\n'); end

    outdir = fullfile(opts.outdir, 'standard');
    ensuredir(outdir);
    toml = fullfile(outdir, 'standard.cshore');

    x  = (0:1:500)';
    z  = linspace(-5, 2, length(x))';
    t  = (0:3600:86400)';
    nt = length(t);

    s = tomlstruct();
    s = set(s, 'options.iprofl',  1);
    s = set(s, 'grid.dx',         1.0);
    s = set(s, 'sediment.d50',    3e-4);
    s = set(s, 'sediment.sg',     2.65);
    s = set(s, 'sediment.porosity', 0.4);

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, ones(nt,1), 8*ones(nt,1), zeros(nt,1)]);

    s = set(s, 'bathymetry.file', 'bathy.csv');
    s = set(s, 'boundary.bc_file', 'waves.csv');

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);

    if opts.plot
        plotstandard(result, 'Standard planar beach -- 1 day');
    end
end

function result = cshoreexamplemultifraction(opts)
% CSHOREEXAMPLEMULTIFRACTION  Three-fraction beach with grain sorting.
%
% Runs a 7-day morphodynamic simulation with fine (0.15mm), medium (0.25mm),
% and coarse (0.5mm) sand fractions. Demonstrates:
%   - [multifraction] TOML section
%   - grainsizes, initialfractions, nlayers, layerthickness
%   - transportformula = "sizeadaptive" (MPM for gravel, CSHORE for sand)
%   - usesizedependentshields = true
%   - Spatial grain-size distribution via fractionsfile

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Example: multifraction (3 sizes, 7-day) ---\n'); end

    outdir = fullfile(opts.outdir, 'multifraction');
    ensuredir(outdir);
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
    writecsv(fullfile(outdir, 'fractions.csv'), {'ffine','fmedium','fcoarse'}, frac);
    writecsv(fullfile(outdir, 'bathy.csv'),     {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'),     {'time','hrms','tp','swl'}, ...
               [t, ones(nt,1), 8*ones(nt,1), zeros(nt,1)]);

    s = tomlstruct();
    s = set(s, 'options.iprofl', 1);
    s = set(s, 'grid.dx',        1.0);
    s = set(s, 'sediment.d50',   2.5e-4);  % bulk representative
    s = set(s, 'bathymetry.file', 'bathy.csv');
    s = set(s, 'boundary.bc_file', 'waves.csv');

    % Multifraction block -- key new capability
    s = set(s, 'multifraction.grainsizes',    [0.15e-3, 0.25e-3, 0.50e-3]);
    s = set(s, 'multifraction.initialfractions', [0.3, 0.5, 0.2]);
    s = set(s, 'multifraction.fractionsfile', 'fractions.csv');
    s = set(s, 'multifraction.nlayers',        3);
    s = set(s, 'multifraction.layerthickness', 0.1);
    s = set(s, 'multifraction.porosity',       0.4);
    s = set(s, 'multifraction.transportformula', 'sizeadaptive');
    s = set(s, 'multifraction.usesizedependentshields', true);
    s = set(s, 'multifraction.usehidingexposure', true);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);

    if opts.plot
        plotmultifraction(result, 'Multifraction -- 3 grain sizes, 7 days');
    end
end

function result = cshoreexampleprovenance(opts)
% CSHOREEXAMPLEPROVENANCE  Sediment provenance tracking.
%
% Tracks the origin of bed sediment as it moves during a storm event.
% Demonstrates the provenance extension: two source regions (offshore vs
% nearshore) are labelled at t=0 and their mixing is tracked through erosion
% and deposition. Output includes bedmasssource[x, t, layer, fraction, source].

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Example: sediment provenance tracking ---\n'); end

    outdir = fullfile(opts.outdir, 'provenance');
    ensuredir(outdir);
    toml = fullfile(outdir, 'provenance.cshore');

    x  = (0:1:500)';
    z  = linspace(-5, 2, length(x))';
    nt = 25;
    t  = linspace(0, 86400, nt)';

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, ones(nt,1), 8*ones(nt,1), zeros(nt,1)]);

    % Provenance: label offshore (x < 200 m) and nearshore (x >= 200 m)
    % The source mask is written as a CSV: one column per source region,
    % 1 where that node belongs to the region, 0 elsewhere.
    src = zeros(length(x), 2);
    src(x < 200, 1) = 1;   % source 1: offshore
    src(x >= 200, 2) = 1;  % source 2: nearshore
    writecsv(fullfile(outdir, 'provenancemask.csv'), {'offshore','nearshore'}, src);

    s = tomlstruct();
    s = set(s, 'options.iprofl', 1);
    s = set(s, 'grid.dx',        1.0);
    s = set(s, 'sediment.d50',   3e-4);
    s = set(s, 'bathymetry.file', 'bathy.csv');
    s = set(s, 'boundary.bc_file', 'waves.csv');

    % Provenance block -- pass mask and source names to the Julia runner
    s = set(s, 'provenance.active',       true);
    s = set(s, 'provenance.sourcefile',  'provenancemask.csv');
    s = set(s, 'provenance.sourcenames', {'offshore', 'nearshore'});

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);

    if opts.plot && isfield(result, 'bedmasssource')
        plotprovenance(result, 'Provenance -- offshore vs nearshore mixing');
    end
end

function result = cshoreexamplethermal(opts)
% CSHOREEXAMPLETHERMAL  Arctic permafrost coast with thermal submodel.
%
% Simulates a 30-day summer thaw event on an ice-rich bluff. Demonstrates:
%   - [thermal] TOML section: heat equation parameters, initial T profile
%   - thermalbcfile: time series of Tair, Twater driving the column model
%   - zbhard evolution driven by active-layer thickening (ALT deepens -> hardbottom lowers)
%   - [diffusion] section: slope-dependent hillslope diffusion gated by ALT
%   - options.isedav = 1: hardbottom supply limitation in wave transport

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Example: Arctic permafrost thermal ---\n'); end

    outdir = fullfile(opts.outdir, 'thermal');
    ensuredir(outdir);
    toml = fullfile(outdir, 'thermal.cshore');

    % Arctic bluff profile: wide intertidal shelf + steep bluff face
    xshelf = (0:2:200)';
    xbluff = (202:2:300)';
    x = [xshelf; xbluff];
    zshelf = linspace(-4, 0.5, length(xshelf))';
    zbluff = linspace(0.5, 6, length(xbluff))';
    z = [zshelf; zbluff];

    % Thermal forcing: warm summer (Tair peaks at +12 degC, Twater at +5 degC)
    days = 30;
    nt   = days + 1;
    t    = linspace(0, days*86400, nt)';
    Tair   = 6 + 6 * sin(pi * (0:days)' / days);   % 0->12->0  degC arc
    Twater = 2 + 3 * sin(pi * (0:days)' / days);   % 2->5->2  degC arc

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, 0.4*ones(nt,1), 6*ones(nt,1), zeros(nt,1)]);
    writecsv(fullfile(outdir, 'thermalbc.csv'), {'time','Tair','Twater'}, ...
               [t, Tair, Twater]);

    s = tomlstruct();
    s = set(s, 'options.iprofl', 1);
    s = set(s, 'options.isedav', 1);   % hardbottom supply limit
    s = set(s, 'grid.dx',        2.0);
    s = set(s, 'sediment.d50',   3e-4);
    s = set(s, 'bathymetry.file', 'bathy.csv');
    s = set(s, 'boundary.bc_file', 'waves.csv');

    % Thermal submodel
    s = set(s, 'thermal.active',     true);
    s = set(s, 'thermal.nz',         30);
    s = set(s, 'thermal.dz',         0.1);
    s = set(s, 'thermal.Tinit',     -5.0);   % frozen initial state
    s = set(s, 'thermal.Tlower',    -5.0);
    s = set(s, 'thermal.moisture',   0.35);    % ice-rich (35% moisture)
    s = set(s, 'thermal.kfrozen',   1.5);
    s = set(s, 'thermal.kthawed',   0.8);
    s = set(s, 'thermal.thermal_bc_file', 'thermalbc.csv');

    % Hillslope diffusion (thermally gated -- only active where thawed)
    s = set(s, 'diffusion.active',          true);
    s = set(s, 'diffusion.Dbase',          0.1);
    s = set(s, 'diffusion.thermalcontrol', true);
    s = set(s, 'diffusion.thawthreshold',  0.01);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);

    if opts.plot
        plotthermal(result, 'Arctic permafrost -- 30-day summer thaw');
    end
end

function result = cshoreexampleaeolian(opts)
% CSHOREEXAMPLEAEOLIAN  Wind-driven aeolian transport on a beach-dune system.
%
% 1-year simulation of aeolian sand supply to a foredune. Demonstrates:
%   - [aeolian] TOML section: Kawamura transport, moisture, vegetation trap
%   - options.iaeolian = 1
%   - Wind forcing via boundary.w10 and boundary.wangle
%   - Per-fraction transport thresholds with multifraction
%   - Dune growth and profile evolution over seasonal wind cycle

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Example: aeolian dune growth (1 year) ---\n'); end

    outdir = fullfile(opts.outdir, 'aeolian');
    ensuredir(outdir);
    toml = fullfile(outdir, 'aeolian.cshore');

    % Beach-dune profile
    xbeach = (0:1:150)';
    xdune  = (151:1:300)';
    x = [xbeach; xdune];
    zbeach = linspace(-3, 1.0, length(xbeach))';
    zdune  = [1.0 + 2.0 * exp(-0.05*(0:length(xdune)-1)')]';
    z = [zbeach; zdune];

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

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl','wangle'}, ...
               [t, hrms, tp, swl, zeros(nt,1)]);
    writecsv(fullfile(outdir, 'wind.csv'),  {'time','w10','wangle'}, ...
               [t, w10, wangle]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',  1);
    s = set(s, 'options.iaeolian', 1);
    s = set(s, 'options.iwind',   1);
    s = set(s, 'grid.dx',         1.0);
    s = set(s, 'sediment.d50',    2.5e-4);
    s = set(s, 'bathymetry.file', 'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');
    s = set(s, 'boundary.wind_file', 'wind.csv');

    % Aeolian transport block
    s = set(s, 'aeolian.active',            true);
    s = set(s, 'aeolian.Ck',                1.8);   % Kawamura coefficient
    s = set(s, 'aeolian.zmeas',            10.0);  % wind measurement height (m)
    s = set(s, 'aeolian.moisture',          0.02);  % background beach moisture
    s = set(s, 'aeolian.runupbuffer',      5.0);   % wet zone: no transport within 5m of runup
    s = set(s, 'aeolian.saturationlength', 5.0);   % fetch-limited adjustment length (m)

    % Vegetation trap: foredune vegetation above z=1.5m slows aeolian transport
    s = set(s, 'aeolian.zcontour',    1.5);   % vegetation starts at this elevation
    s = set(s, 'aeolian.decaylength', 10.0);  % exponential decay scale (m)

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);

    if opts.plot
        plotaeolian(result, 'Aeolian dune growth -- 1-year seasonal cycle');
    end
end

function result = cshoreexamplearcticcombined(opts)
% CSHOREEXAMPLEARCTICCOMBINED  Full Arctic coast: aeolian + thermal + diffusion.
%
% Combines all three extensions for a permafrost Arctic barrier island:
%   - Thermal submodel: summer thaw drives hardbottom retreat
%   - Hillslope diffusion: thermally-gated slope relaxation
%   - Aeolian transport: onshore wind supplies sand to the backshore dune
%   - Multifraction: bimodal gravel + sand beach typical of Arctic coasts
%   - Wave overtopping: low-lying barrier island scenario

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Example: Arctic combined (thermal + aeolian + multifraction) ---\n'); end

    outdir = fullfile(opts.outdir, 'arctic');
    ensuredir(outdir);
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
    Tair  = -2  + 8*sin(phase);   % spring thaw arc: -2 to +6  degC
    Twater = 0  + 3*sin(phase);
    w10    = 5   + 3*cos(phase);
    wangle = 15 * ones(nt, 1);

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [t, hrms, tp, swl]);
    writecsv(fullfile(outdir, 'wind.csv'),  {'time','w10','wangle'}, ...
               [t, w10, wangle]);
    writecsv(fullfile(outdir, 'thermalbc.csv'), {'time','Tair','Twater'}, ...
               [t, Tair, Twater]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',   1);
    s = set(s, 'options.iaeolian', 1);
    s = set(s, 'options.iwind',    1);
    s = set(s, 'options.isedav',   1);
    s = set(s, 'grid.dx',          2.0);
    s = set(s, 'bathymetry.file',  'bathy.csv');
    s = set(s, 'boundary.bc_file', 'waves.csv');
    s = set(s, 'boundary.wind_file', 'wind.csv');

    % Bimodal gravel + sand (Arctic beach)
    s = set(s, 'sediment.d50',    5e-3);   % representative bulk
    s = set(s, 'multifraction.grainsizes',    [2.5e-4, 4.0e-3]);  % sand + gravel
    s = set(s, 'multifraction.initialfractions', [0.4, 0.6]);
    s = set(s, 'multifraction.nlayers',        3);
    s = set(s, 'multifraction.layerthickness', 0.15);
    s = set(s, 'multifraction.porosity',       0.38);
    s = set(s, 'multifraction.transportformula', 'sizeadaptive');
    s = set(s, 'multifraction.usesizedependentshields', true);

    % Thermal submodel
    s = set(s, 'thermal.active',          true);
    s = set(s, 'thermal.nz',              30);
    s = set(s, 'thermal.dz',              0.1);
    s = set(s, 'thermal.Tinit',          -4.0);
    s = set(s, 'thermal.Tlower',         -4.0);
    s = set(s, 'thermal.moisture',        0.40);   % ice-rich permafrost
    s = set(s, 'thermal.thermal_bc_file', 'thermalbc.csv');

    % Hillslope diffusion (thermally gated)
    s = set(s, 'diffusion.active',          true);
    s = set(s, 'diffusion.Dbase',          0.05);
    s = set(s, 'diffusion.thermalcontrol', true);

    % Aeolian
    s = set(s, 'aeolian.active',           true);
    s = set(s, 'aeolian.Ck',               1.8);
    s = set(s, 'aeolian.moisture',         0.03);
    s = set(s, 'aeolian.runupbuffer',     3.0);
    s = set(s, 'aeolian.zcontour',        2.0);
    s = set(s, 'aeolian.decaylength',     8.0);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);

    if opts.plot
        plotarctic(result, 'Arctic barrier island -- thermal + aeolian + multifraction, 60 days');
    end
end

% =========================================================================
%  FIELD-DATA DEMO CASES
% =========================================================================

function result = cshoredemo_aeolian(opts)
% CSHOREDEMO_AEOLIAN  Oysterville Pacific NW: marine+aeolian exchange, 30 days.
%
% Dissipative 4-bar beach-dune system with summer Pacific NW swell and
% onshore wind. Shows intertidal-bar migration and aeolian sand supply to
% the foredune. Based on the SEDEX2 field campaign (Cohn & Ruggiero 2017,
% Cohn et al. 2018 GRL).
%
% Profile: synthetic Oysterville-like 4-bar dissipative profile.
% Forcing:  Pacific NW summer swell (Hs~1.5m, Tp~10s) + mixed semidiurnal
%           tide + onshore SW wind (~7 m/s).
% Options:  iprofl=1, iaeolian=1, iwind=1

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: aeolian -- Oysterville 4-bar beach-dune (30 days) ---\n'); end

    outdir = fullfile(opts.outdir, 'aeolian_field');
    ensuredir(outdir);
    toml = fullfile(outdir, 'aeolian_field.cshore');

    % Oysterville-like 4-bar dissipative profile
    x    = (0:1:620)';
    L    = x(end);
    z_bg = -7.0 + 10.0 * (x / L).^1.3;   % background shoreface

    gauss = @(xc, amp, sig) amp * exp(-0.5 * ((x - xc) / sig).^2);
    z = z_bg + gauss(180, 0.80, 30) ...   % outer subtidal bar (~-4 m)
             + gauss(310, 0.60, 25) ...   % inner subtidal bar (~-2 m)
             + gauss(420, 0.55, 20) ...   % outer intertidal bar (~-0.5 m)
             + gauss(480, 0.40, 12);      % inner intertidal bar (~+0.3 m)
    % Dune above berm (~x>510): exponential foredune
    dune_mask = x > 510;
    z(dune_mask) = z(dune_mask) + 1.8 * exp(-0.06 * (x(dune_mask) - 510));

    % 30-day summer swell + mixed semidiurnal tide + onshore wind
    days = 30;
    nt   = days * 24 + 1;
    t    = linspace(0, days*86400, nt)';
    phase = 2*pi*(0:nt-1)' / (nt-1);

    hrms   = (1.5 + 0.10*sin(phase*3)) / sqrt(2);
    hrms = hrms*0;
    tp     = 10  + 2.0*sin(phase*2);
    swl    = 0.60*sin(2*pi*t/44712) + 0.50*sin(2*pi*t/86400);  % M2 + K1
    w10    = 7.0 + 2.0*sin(phase);
    wangle = 80*ones(nt, 1);   % ~onshore (0=shore-normal, 90=shore-parallel)

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'},              [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, [t, hrms, tp, swl]);
    writecsv(fullfile(outdir, 'wind.csv'),  {'time','w10','wangle'},    [t, w10, wangle]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.iaeolian',  1);
    s = set(s, 'options.iwind',     1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           1.0);
    s = set(s, 'sediment.d50',      2.0e-4);   % 0.20 mm Oysterville fine sand
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.40);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');
    s = set(s, 'boundary.wind_file', 'wind.csv');

    s = set(s, 'aeolian.active',           true);
    s = set(s, 'aeolian.Ck',               1.5);
    s = set(s, 'aeolian.moisture',         0.02);
    s = set(s, 'aeolian.runupbuffer',      5.0);
    s = set(s, 'aeolian.zcontour',         3.0);   % vegetation starts at dune toe
    s = set(s, 'aeolian.decaylength',      20.0);
    s = set(s, 'aeolian.saturationlength', 20.0);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.z_initial = z;

    if opts.plot
        plotdemo_aeolian(result, 'Oysterville beach-dune: marine + aeolian exchange (30 days)');
    end
end

function result = cshoredemo_sandbars(opts)
% CSHOREDEMO_SANDBARS  Intertidal sandbar welding -- Oysterville WA, 14 days.
%
% Fair-weather Pacific NW summer conditions on a dissipative 4-bar profile.
% Demonstrates onshore bar migration (~2-5 m/day) driven by infragravity
% and mean flows under shoaling swell. Based on Cohn & Ruggiero (2017).
%
% No aeolian -- focuses on hydrodynamic bar migration physics.
% Options:  iprofl=1 (morphodynamics active)

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: sandbars -- Oysterville intertidal bar welding (14 days) ---\n'); end

    outdir = fullfile(opts.outdir, 'sandbars');
    ensuredir(outdir);
    toml = fullfile(outdir, 'sandbars.cshore');

    % Same 4-bar profile (no dune augmentation)
    x    = (0:1:600)';
    L    = x(end);
    z_bg = -7.0 + 10.0 * (x / L).^1.3;
    gauss = @(xc, amp, sig) amp * exp(-0.5 * ((x - xc) / sig).^2);
    z = z_bg + gauss(180, 0.80, 30) + gauss(310, 0.60, 25) ...
             + gauss(420, 0.55, 20) + gauss(480, 0.40, 12);

    % 14-day summer forcing
    days = 14;
    nt   = days * 24 + 1;
    t    = linspace(0, days*86400, nt)';

    hrms = (1.5 + 0.25*sin(2*pi*(0:nt-1)'/(nt-1)*4)) / sqrt(2);
    tp   = 10  + 1.50*sin(2*pi*(0:nt-1)'/(nt-1)*2);
    swl  = 0.60*sin(2*pi*t/44712) + 0.50*sin(2*pi*t/86400);   % mixed semidiurnal

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'},              [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, [t, hrms, tp, swl]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           1.0);
    s = set(s, 'sediment.d50',      2.0e-4);
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.40);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.z_initial = z;

    if opts.plot
        plotdemo_sandbars(result, 'Intertidal bar welding -- Oysterville WA (14 days)');
    end
end

function result = cshoredemo_thermal(opts)
% CSHOREDEMO_THERMAL  Kugluktuk Arctic coast -- summer thaw with real forcing.
%
% Uses a real bathymetric/topographic profile from the Kugluktuk PCB
% transect (manual_14, July 2023) and wave+thermal forcing from
% KUG_MODEL_TIMESERIES_2023_2024.csv. Demonstrates thermally-gated
% hardbottom supply and hillslope diffusion on an ice-rich Arctic beach.
%
% REQUIRED: opts.kugluktuk_dir = '/path/to/Canada/Kugluktuk'
%   Falls back to a synthetic bluff profile if not set.
% Options:  iprofl=1, isedav=1, thermal.active=true, diffusion.active=true

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: thermal -- Kugluktuk Arctic coast summer thaw ---\n'); end

    outdir = fullfile(opts.outdir, 'thermal_kug');
    ensuredir(outdir);
    toml = fullfile(outdir, 'thermal_kug.cshore');

    [x, z, forcing, has_real] = loadkugdata(opts);

    nt = length(forcing.t);
    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [forcing.t, forcing.hrms, forcing.tp, forcing.swl]);
    if has_real
        Tair   = forcing.Tair;
        Twater = forcing.Twater;
    else
        phase  = pi * (0:nt-1)' / (nt-1);
        Tair   = 6 + 8 * sin(phase);
        Twater = 2 + 4 * sin(phase);
    end
    writecsv(fullfile(outdir, 'thermalbc.csv'), {'time','Tair','Twater'}, ...
               [forcing.t, Tair, Twater]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.isedav',    1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           2.0);
    s = set(s, 'sediment.d50',      2.0e-4);
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.40);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');

    s = set(s, 'thermal.active',           true);
    s = set(s, 'thermal.nz',               30);
    s = set(s, 'thermal.dz',               0.1);
    s = set(s, 'thermal.Tinit',           -3.0);
    s = set(s, 'thermal.Tlower',          -3.0);
    s = set(s, 'thermal.moisture',         0.35);
    s = set(s, 'thermal.kfrozen',          1.5);
    s = set(s, 'thermal.kthawed',          0.8);
    s = set(s, 'thermal.thermal_bc_file',  'thermalbc.csv');

    s = set(s, 'diffusion.active',          true);
    s = set(s, 'diffusion.Dbase',           0.08);
    s = set(s, 'diffusion.thermalcontrol',  true);
    s = set(s, 'diffusion.thawthreshold',   0.01);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.has_real_data = has_real;
    result.z_initial     = z;

    if opts.plot
        plotdemo_thermal(result, 'Kugluktuk Arctic coast -- summer thaw');
    end
end

function result = cshoredemo_longterm(opts)
% CSHOREDEMO_LONGTERM  Tuktoyaktuk -- 1-year decadal hindcast.
%
% Uses the 2004 measured profile and hourly wave+water-level forcing from
% forcing_hourly.csv (first year: Aug 2004 - Aug 2005). Compares modelled
% bed-level change to the 2016 survey.
%
% REQUIRED: opts.tuktoyaktuk_dir = '/path/to/Canada/Tuktoyaktuk'
%   Falls back to a synthetic simulation if not set.
% Options:  iprofl=1

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: longterm -- Tuktoyaktuk 1-year hindcast vs survey ---\n'); end

    outdir = fullfile(opts.outdir, 'longterm_tuk');
    ensuredir(outdir);
    toml = fullfile(outdir, 'longterm_tuk.cshore');

    [x, z0, z_survey, forcing, has_real] = loadtukdata(opts);

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z0]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [forcing.t, forcing.hrms, forcing.tp, forcing.swl]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           1.0);
    s = set(s, 'sediment.d50',      3.0e-4);   % calibrated for Tuk
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.40);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.has_real_data = has_real;
    result.z_initial     = z0;
    result.z_survey      = z_survey;
    result.x_shared      = x;

    if opts.plot
        plotdemo_longterm(result, 'Tuktoyaktuk -- 1-year hindcast');
    end
end

function result = cshoredemo_nourishment(opts)
% CSHOREDEMO_NOURISHMENT  FRF Duck 1996 -- beach nourishment storm response.
%
% Uses the FRF y=960 transect survey 771 (August 19 1996) as the initial
% profile and the FRF tide gauge water level. Applies representative fall
% storm wave conditions to demonstrate nourished-beach erosion response.
%
% Data from: examples/benchmarks/field/data/frf_duck/digest/ (in-repo).
% Options:  iprofl=1

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: nourishment -- FRF Duck 1996 beach nourishment response ---\n'); end

    outdir = fullfile(opts.outdir, 'nourishment_frf');
    ensuredir(outdir);
    toml = fullfile(outdir, 'nourishment_frf.cshore');

    rroot      = reporoot();
    digestdir  = fullfile(rroot, 'examples', 'benchmarks', 'field', 'data', 'frf_duck', 'digest');
    surveyfile = fullfile(digestdir, 'surveys_y960_tol10_19960801_19961231.csv');
    wlfile     = fullfile(digestdir, 'waterlevel_19960801_19961231.csv');
    has_frf    = (exist(surveyfile, 'file') == 2) && (exist(wlfile, 'file') == 2);

    if has_frf
        % --- Load survey 771 as initial profile ---
        S = readtable(surveyfile, 'TextType', 'string');
        surv_num = double(S.surveyNumber);
        mask771  = surv_num == 771;
        xfrf     = double(S.xFRF(mask771));
        zelev    = double(S.elevation(mask771));

        % At FRF Duck xFRF increases offshore (xFRF=387 is deep, xFRF=37 is beach).
        % CSHORE x=0 at offshore end -> x_cshore = xFRF_max - xFRF
        xfrf_max  = max(xfrf);
        x_cshore_raw = xfrf_max - xfrf;   % 0 at offshore, increases onshore

        % Sort ascending by CSHORE x
        [x_sorted, idx] = sort(x_cshore_raw, 'ascend');
        z_sorted = zelev(idx);
        [xuniq, uidx] = unique(x_sorted);
        zuniq = z_sorted(uidx);

        dx = 1.0;
        x  = (xuniq(1):dx:xuniq(end))';
        z  = interp1(xuniq, zuniq, x, 'linear');

        if opts.verbose
            fprintf('  FRF survey 771: %d pts, depth=[%.2f, %.2f] m, cross-shore=%.0f m\n', ...
                    length(x), min(z), max(z), max(x));
        end

        % --- Load tide gauge water level ---
        WL     = readtable(wlfile, 'TextType', 'string');
        wl_str = regexprep(string(WL.time), '(\d{2}:\d{2}:\d{2})\.\d+$', '$1');
        wl_dt  = datetime(wl_str, 'InputFormat', 'uuuu-MM-dd''T''HH:mm:ss');
        wl_sec = seconds(wl_dt - wl_dt(1));
        swl_raw = double(WL.swl_navd88);

        % Use 20-day window; resample to 1-hour intervals
        mask_t  = wl_sec <= 20*86400;
        t_fine  = wl_sec(mask_t);
        swl_fine = swl_raw(mask_t);
        t_hourly = (0:3600:t_fine(end))';
        swl      = interp1(t_fine, swl_fine, t_hourly, 'linear', 'extrap');
        nt       = length(t_hourly);
        t        = t_hourly;

        % Synthetic fall wave forcing representative of Duck NC (Sep-Oct 1996)
        % Calm background + one nor'easter spike around day 10
        phase = 2*pi*(0:nt-1)'/(nt-1);
        hrms  = (0.8 + 0.6 * (sin(phase*3)).^2) / sqrt(2);   % 3 moderate events
        tp    = 8 + 4 * sin(phase*2);
        t_storm = t(1) + 10*86400;
        hrms  = hrms + 1.5/sqrt(2) * exp(-((t - t_storm)/(1.5*86400)).^2);

    else
        if opts.verbose
            fprintf('  FRF data not found in repo -- using synthetic nourished profile\n');
        end
        % Synthetic nourished FRF-like beach
        x   = (0:1:380)';
        z_bg = -6.0 + 8.5 * (x / x(end)).^1.2;
        z_nourish = 0.6 * exp(-0.5 * ((x - 270) / 35).^2);
        z   = z_bg + z_nourish;

        days = 20;
        nt   = days * 24 + 1;
        t    = linspace(0, days*86400, nt)';
        phase = 2*pi*(0:nt-1)'/(nt-1);
        hrms = (0.9 + 0.7 * sin(phase*2)) / sqrt(2);
        tp   = 9 + 3 * sin(phase);
        swl  = 0.30 * sin(2*pi*t/44712);
    end

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'},              [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, [t, hrms, tp, swl]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           1.0);
    s = set(s, 'sediment.d50',      2.0e-4);   % D50=0.20mm (FRF fine sand)
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.40);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.has_real_data = has_frf;
    result.z_initial     = z;

    if opts.plot
        plotdemo_nourishment(result, 'FRF Duck -- beach nourishment storm response');
    end
end

function result = cshoredemo_bluff(opts)
% CSHOREDEMO_BLUFF  Kugluktuk permafrost bluff -- multifraction + thermal.
%
% Multifraction simulation (coarse gravel + sand + fine silt) on a real
% Kugluktuk Arctic permafrost bluff profile. The thermal submodel drives
% hardbottom retreat as the active layer thickens. A coarse lag deposit
% accumulates at the bluff toe as fine sediment is removed by waves.
%
% REQUIRED: opts.kugluktuk_dir = '/path/to/Canada/Kugluktuk'
%   Falls back to a synthetic bluff if not set.
% Options:  iprofl=1, isedav=1, multifraction, thermal, diffusion

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: bluff -- Kugluktuk permafrost multifraction bluff ---\n'); end

    outdir = fullfile(opts.outdir, 'bluff_kug');
    ensuredir(outdir);
    toml = fullfile(outdir, 'bluff_kug.cshore');

    [x, z, forcing, has_real] = loadkugdata(opts);

    nt = length(forcing.t);
    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
               [forcing.t, forcing.hrms, forcing.tp, forcing.swl]);
    if has_real
        Tair   = forcing.Tair;
        Twater = forcing.Twater;
    else
        phase  = pi * (0:nt-1)' / (nt-1);
        Tair   = 5 + 10 * sin(phase);
        Twater = 1 +  4 * sin(phase);
    end
    writecsv(fullfile(outdir, 'thermalbc.csv'), {'time','Tair','Twater'}, ...
               [forcing.t, Tair, Twater]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.isedav',    1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           2.0);
    s = set(s, 'sediment.d50',      2.5e-4);   % bulk representative
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.40);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');

    % Multifraction: gravel lag + sand beach + silt permafrost matrix
    s = set(s, 'multifraction.grainsizes',           [8.0e-3, 2.5e-4, 6.0e-5]);
    s = set(s, 'multifraction.initialfractions',     [0.20, 0.50, 0.30]);
    s = set(s, 'multifraction.nlayers',              4);
    s = set(s, 'multifraction.layerthickness',       0.15);
    s = set(s, 'multifraction.porosity',             0.38);
    s = set(s, 'multifraction.transportformula',     'sizeadaptive');
    s = set(s, 'multifraction.usesizedependentshields', true);
    s = set(s, 'multifraction.usehidingexposure',    true);

    % Thermal (permafrost)
    s = set(s, 'thermal.active',           true);
    s = set(s, 'thermal.nz',               30);
    s = set(s, 'thermal.dz',               0.1);
    s = set(s, 'thermal.Tinit',           -5.0);
    s = set(s, 'thermal.Tlower',          -5.0);
    s = set(s, 'thermal.moisture',         0.40);
    s = set(s, 'thermal.kfrozen',          1.5);
    s = set(s, 'thermal.kthawed',          0.8);
    s = set(s, 'thermal.thermal_bc_file',  'thermalbc.csv');

    s = set(s, 'diffusion.active',          true);
    s = set(s, 'diffusion.Dbase',           0.05);
    s = set(s, 'diffusion.thermalcontrol',  true);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.has_real_data = has_real;
    result.z_initial     = z;

    if opts.plot
        plotdemo_bluff(result, 'Kugluktuk -- permafrost bluff, multifraction + thermal');
    end
end

function result = cshoredemo_revetment(opts)
% CSHOREDEMO_REVETMENT  NRC Lab GNNA armor-stone revetment (Froude-scaled 1:10).
%
% Uses the GNNA armored revetment profile from the NRC Hydraulics laboratory
% at 1:10 model scale and Froude-scales to prototype (x*10, z*10, Tp*sqrt(10)).
% Demonstrates multifraction gravel-armor + sandy-beach wave-structure
% interaction under a 12-hour storm.
%
% REQUIRED: opts.nrclab_dir = '/path/to/Canada/NRC Lab'
%   Falls back to a synthetic revetment profile if not set.
% Options:  iprofl=1, multifraction (gravel armor + sand)

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose; fprintf('\n--- Demo: revetment -- NRC Lab GNNA armor stone (Froude-scaled 1:10) ---\n'); end

    outdir = fullfile(opts.outdir, 'revetment_nrc');
    ensuredir(outdir);
    toml = fullfile(outdir, 'revetment_nrc.cshore');

    has_real = false;
    if isfield(opts, 'nrclab_dir') && ~isempty(opts.nrclab_dir) && exist(opts.nrclab_dir, 'dir')
        profpath = fullfile(opts.nrclab_dir, 'csv_data', 'profiles', 'GNNA_Initial.csv');
        if exist(profpath, 'file') == 2
            P        = readmatrix(profpath);
            x_model  = P(:, 1);
            z_model  = P(:, 2);
            Ls       = 10;                   % Froude scale 1:10
            x_proto  = x_model * Ls;
            z_proto  = z_model * Ls;
            x_cshore = x_proto - x_proto(1); % x=0 at offshore end
            [x_cshore, uid] = unique(x_cshore);
            z_cshore = z_proto(uid);
            has_real = true;
            if opts.verbose
                fprintf('  NRC GNNA: %d pts, x=[%.0f, %.0f] m, z=[%.2f, %.2f] m (prototype)\n', ...
                        length(x_cshore), min(x_cshore), max(x_cshore), min(z_cshore), max(z_cshore));
            end
        end
    end

    if ~has_real
        if opts.verbose; fprintf('  [INFO] opts.nrclab_dir not set -- using synthetic revetment profile\n'); end
        % Synthetic revetment: shelf -> beach -> gravel berm -> revetment -> bluff
        x_pts  = [  0,  50,  80,  90,  90, 130, 132, 150, 200];
        z_pts  = [-4.0, -3.0, 0.0, 0.5, 0.5, 2.5, 2.5, 5.0, 5.0];
        x_cshore = (0:1:200)';
        z_cshore = interp1(x_pts, z_pts, x_cshore, 'linear', 'extrap');
    end

    % Prototype storm forcing (Froude-scaled from lab: Hs_lab~0.2m, Tp_lab~2s)
    % Prototype: Hs~2m, Tp~6.3s, storm duration = 12 hours
    nt   = 145;   % 5-min intervals over 12 hours
    t    = linspace(0, 12*3600, nt)';
    env  = sin(pi * (0:nt-1)' / (nt-1));   % half-sine storm envelope
    hrms = (2.0 * env) / sqrt(2);
    tp   = 6.3 + 1.5 * env;
    swl  = 0.5 * env;                       % storm surge

    x = x_cshore(:);
    z = z_cshore(:);

    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'},              [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, [t, hrms, tp, swl]);

    s = tomlstruct();
    s = set(s, 'options.iprofl',    1);
    s = set(s, 'options.iwcint',    0);   % wave-current interaction off
    s = set(s, 'breaker_delay',     0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',           1.0);
    s = set(s, 'sediment.d50',      2.0e-2);   % bulk (gravel)
    s = set(s, 'sediment.sg',       2.65);
    s = set(s, 'sediment.porosity', 0.38);
    s = set(s, 'bathymetry.file',   'bathy.csv');
    s = set(s, 'boundary.bc_file',  'waves.csv');

    % Multifraction: armor stone + gravel fill + sand beach
    s = set(s, 'multifraction.grainsizes',       [5.0e-2, 1.0e-2, 2.0e-4]);
    s = set(s, 'multifraction.initialfractions', [0.50, 0.20, 0.30]);
    s = set(s, 'multifraction.nlayers',          4);
    s = set(s, 'multifraction.layerthickness',   0.20);
    s = set(s, 'multifraction.porosity',         0.38);
    s = set(s, 'multifraction.transportformula', 'sizeadaptive');
    s = set(s, 'multifraction.usesizedependentshields', true);

    writetoml(toml, s);
    result = cshorejlrun(toml, opts);
    result.has_real_data = has_real;
    result.z_initial     = z;

    if opts.plot
        plotdemo_revetment(result, 'NRC Lab armor-stone revetment (Froude-scaled 1:10)');
    end
end

% =========================================================================
%  DATA LOADERS
% =========================================================================

function [x, z, forcing, has_real] = loadkugdata(opts)
% LOADKUGDATA  Load Kugluktuk profile (manual_14) and summer 2023 forcing.
%
% Profile:  northing,easting,local_cross_shore_distance_m,elevation_m
%           Uses col3 (cross-shore distance) and col4 (elevation).
%           x=0 is the offshore end. Truncated to x<=500 m.
% Forcing:  time,Hs_m,Tp_s,Dm_deg,water_level_m_CGVD2013,sst_C,air_temp_C,
%           wind_speed_ms,wind_dir_deg
%           Converts Hs to Hrms = Hs/sqrt(2).

    has_real = false;
    kug_dir  = '';
    if isfield(opts, 'kugluktuk_dir') && ~isempty(opts.kugluktuk_dir) && exist(opts.kugluktuk_dir, 'dir')
        kug_dir = opts.kugluktuk_dir;
    end

    if ~isempty(kug_dir)
        profpath  = fullfile(kug_dir, 'PCB', 'Model_Transects', ...
            'manual_endpoint_model_input_bathy_topo_20230717_20240623', ...
            'csv', 'manual_14', 'manual_14_20230717_bathy_topo_model_input.csv');
        forcepath = fullfile(kug_dir, 'PCB', 'Waves', 'KUG_MODEL_TIMESERIES_2023_2024.csv');
    else
        profpath  = '';
        forcepath = '';
    end

    if ~isempty(profpath) && exist(profpath, 'file') == 2 && exist(forcepath, 'file') == 2
        % --- Profile ---
        P    = readmatrix(profpath);
        xr   = P(:, 3);   % local cross-shore distance (m)
        zr   = P(:, 4);   % elevation (m)
        % Keep x >= 0, truncate at 500 m
        ok   = xr >= 0 & xr <= 500;
        xr   = xr(ok);
        zr   = zr(ok);
        dx   = 2.0;
        x    = (xr(1):dx:xr(end))';
        z    = interp1(xr, zr, x, 'linear', 'extrap');
        z    = z(:);

        % --- Forcing ---
        F     = readtable(forcepath, 'TextType', 'string');
        t_dt  = datetime(F.time, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
        t_sec = seconds(t_dt - t_dt(1));

        Hs = double(F.Hs_m);
        Tp = double(F.Tp_s);
        WL = double(F.water_level_m_CGVD2013);
        Tw = double(F.sst_C);
        Ta = double(F.air_temp_C);
        W  = double(F.wind_speed_ms);
        Wd = double(F.wind_dir_deg);

        hrms = Hs / sqrt(2);
        hrms(~isfinite(hrms) | hrms < 0.01) = 0.01;
        Tp(~isfinite(Tp)   | Tp < 1)        = 6.0;
        WL(~isfinite(WL))                   = 0.0;
        Tw(~isfinite(Tw))                   = 2.0;
        Ta(~isfinite(Ta))                   = 5.0;

        forcing.t      = t_sec;
        forcing.hrms   = hrms;
        forcing.tp     = Tp;
        forcing.swl    = WL;
        forcing.Twater = Tw;
        forcing.Tair   = Ta;
        forcing.w10    = W;
        forcing.wangle = Wd;
        has_real = true;

        if opts.verbose
            fprintf('  KUG profile: %d pts, x=[%.0f, %.0f] m, z=[%.2f, %.2f] m\n', ...
                    length(x), min(x), max(x), min(z), max(z));
            fprintf('  KUG forcing: %d hours (%.0f days)\n', length(t_sec), t_sec(end)/86400);
        end
    else
        if opts.verbose
            fprintf('  [INFO] Kugluktuk data not found -- synthetic profile\n');
            fprintf('         Set opts.kugluktuk_dir to use real data.\n');
        end
        % Synthetic Arctic bluff profile
        x  = (0:2:300)';
        z  = -4.0 + 6.5 * (x / x(end)).^1.2;
        % Steepen above x=250 to simulate bluff face
        bluff = x > 250;
        z(bluff) = z(bluff) + (x(bluff) - 250) * 0.08;

        % Synthetic 60-day summer Arctic forcing
        days = 60;
        nt   = days * 24 + 1;
        t    = linspace(0, days*86400, nt)';
        ph   = pi * (0:nt-1)' / (nt-1);

        forcing.t      = t;
        forcing.hrms   = (0.3 + 0.2*sin(ph)) / sqrt(2);
        forcing.tp     = 6 + 2*sin(ph);
        forcing.swl    = 0.2*sin(2*pi*t/44712);
        forcing.Twater = 2 + 4*sin(ph);
        forcing.Tair   = 5 + 10*sin(ph);
        forcing.w10    = 5 + 3*cos(ph);
        forcing.wangle = 30*ones(nt, 1);
    end
end

function [x, z0, z_survey, forcing, has_real] = loadtukdata(opts)
% LOADTUKDATA  Load Tuktoyaktuk 2004 profile and first year of hourly forcing.
%
% Profile:  distance_m, z_2004_m, z_2016_m, ... (interpolated to 1 m grid)
% Forcing:  time, water_level_m, swh, mwp, mwd, ... (first 8760 hours = 1 yr)
%           Converts swh to Hrms = swh/sqrt(2).

    has_real = false;
    tuk_dir  = '';
    if isfield(opts, 'tuktoyaktuk_dir') && ~isempty(opts.tuktoyaktuk_dir) && exist(opts.tuktoyaktuk_dir, 'dir')
        tuk_dir = opts.tuktoyaktuk_dir;
    end

    if ~isempty(tuk_dir)
        profpath  = fullfile(tuk_dir, 'CSHORE', 'bathy_topo_profiles_interpolated.csv');
        forcepath = fullfile(tuk_dir, 'CSHORE', 'forcing_hourly.csv');
    else
        profpath  = '';
        forcepath = '';
    end

    if ~isempty(profpath) && exist(profpath, 'file') == 2 && exist(forcepath, 'file') == 2
        % --- Profile ---
        P      = readmatrix(profpath);
        xr     = P(:, 1);
        z0r    = P(:, 2);   % 2004 initial
        zfr    = P(:, 3);   % 2016 survey (comparison target)
        dx     = 1.0;
        x      = (xr(1):dx:xr(end))';
        z0     = interp1(xr, z0r, x, 'linear', 'extrap');
        z_survey = interp1(xr, zfr, x, 'linear', 'extrap');

        % --- Forcing (first year) ---
        n_use  = min(8760, countlines(forcepath) - 1);   % 1 year = 8760 h
        F      = readtable(forcepath, 'TextType', 'string');
        F      = F(1:n_use, :);
        t_dt   = datetime(F.time, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
        t_sec  = seconds(t_dt - t_dt(1));

        swh  = double(F.swh);
        mwp  = double(F.mwp);
        wl   = double(F.water_level_m);

        hrms = swh / sqrt(2);
        hrms(~isfinite(hrms) | hrms < 0.01) = 0.01;
        mwp(~isfinite(mwp)   | mwp < 1)     = 5.0;
        wl(~isfinite(wl))                    = 0.0;

        forcing.t    = t_sec;
        forcing.hrms = hrms;
        forcing.tp   = mwp;
        forcing.swl  = wl;
        has_real = true;

        if opts.verbose
            fprintf('  TUK profile: %d pts, x=[%.0f, %.0f] m, z0=[%.2f, %.2f] m\n', ...
                    length(x), min(x), max(x), min(z0), max(z0));
            fprintf('  TUK forcing: %d hours (1 year)\n', length(t_sec));
        end
    else
        if opts.verbose
            fprintf('  [INFO] Tuktoyaktuk data not found -- synthetic profile\n');
            fprintf('         Set opts.tuktoyaktuk_dir to use real data.\n');
        end
        % Synthetic Arctic coastal profile
        x        = (0:1:400)';
        z0       = -4.0 + 7.0 * (x / x(end)).^1.15;
        z_survey = z0 - 0.25 * exp(-0.5 * ((x - 200)/80).^2);  % notional erosion

        days = 365;
        nt   = days * 24 + 1;
        t    = linspace(0, days*86400, nt)';
        ph   = 2*pi*(0:nt-1)'/(nt-1);
        forcing.t    = t;
        forcing.hrms = max(0.05, (0.4 + 0.35*sin(ph + pi))) / sqrt(2);
        forcing.tp   = 6 + 3*sin(ph + pi);
        forcing.swl  = 0.30*sin(ph + pi) + 0.15*sin(2*pi*t/44712);
    end
end

function n = countlines(filepath)
% Count number of lines in a text file (fast fread approach).
    fid = fopen(filepath, 'r');
    raw = fread(fid);
    fclose(fid);
    n = sum(raw == 10);   % newline characters
end

% =========================================================================
%  DEMO PLOT FUNCTIONS
% =========================================================================

function plotdemo_aeolian(r, ttl)
% 3-panel: profiles, bed-level change, wave heights
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    z0 = r.z_initial;  zf = r.zb(:, nt);

    ax1 = subplot(1,3,1);
    fill([r.x; flipud(r.x)], [z0; flipud(zf)], [0.85 0.78 0.60], 'EdgeColor','none','FaceAlpha',0.5);
    hold on;
    plot(r.x, z0, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Initial');
    plot(r.x, zf, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Final (30 d)');
    plot(r.x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Profile evolution'); legend('Location','northwest','FontSize',8);
    ylim([-8 5]); grid on; box on;

    ax2 = subplot(1,3,2);
    dzb = zf - z0;
    barh_colored(ax2, r.x, dzb);
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Bed-level change'); grid on; box on;

    ax3 = subplot(1,3,3);
    if isfield(r, 'hrms') && ~isempty(r.hrms)
        plot(r.x, r.hrms(:, nt), 'b-', 'LineWidth', 1.5);
        hold on;
        plot(r.x, r.hrms(:, 1), 'k--', 'LineWidth', 1.0);
        legend('Final', 'Initial', 'Location', 'northwest', 'FontSize', 8);
    end
    xlabel('Cross-shore distance (m)'); ylabel('H_{rms} (m)');
    title('Wave heights'); grid on; box on;

    sgtitle(ttl, 'FontSize', 11, 'FontWeight', 'bold');
end

function plotdemo_sandbars(r, ttl)
% 3-panel: initial profile + 4 snapshots, dzb, wave heights
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    z0 = r.z_initial;

    % Pick 4 evenly-spaced time snapshots
    snap_idx = round(linspace(1, nt, 5));
    snap_days = r.time(snap_idx) / 86400;
    cmap = winter(length(snap_idx));

    ax1 = subplot(1,3,1);
    plot(r.x, z0, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Initial');
    hold on;
    for k = 1:length(snap_idx)
        plot(r.x, r.zb(:, snap_idx(k)), 'Color', cmap(k,:), 'LineWidth', 1.4, ...
             'DisplayName', sprintf('%.0fd', snap_days(k)));
    end
    plot(r.x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Bar migration (snapshots)'); legend('Location','northwest','FontSize',7);
    ylim([-8 4]); grid on; box on;

    ax2 = subplot(1,3,2);
    dzb = r.zb(:, nt) - z0;
    barh_colored(ax2, r.x, dzb);
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Net bed-level change (14 d)'); grid on; box on;

    ax3 = subplot(1,3,3);
    if isfield(r, 'hrms') && ~isempty(r.hrms)
        plot(r.x, r.hrms(:, nt), 'b-', 'LineWidth', 1.5);
    end
    xlabel('Cross-shore distance (m)'); ylabel('H_{rms} (m)');
    title('Wave heights (final)'); grid on; box on;

    sgtitle(ttl, 'FontSize', 11, 'FontWeight', 'bold');
end

function plotdemo_thermal(r, ttl)
% 3-panel: profiles, active-layer thickness or dzb, wave heights
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    z0 = r.z_initial;  zf = r.zb(:, nt);

    ax1 = subplot(1,3,1);
    plot(r.x, z0, 'b-',  'LineWidth', 1.5, 'DisplayName', 'Initial');
    hold on;
    plot(r.x, zf, 'r-',  'LineWidth', 1.5, 'DisplayName', 'Final');
    if isfield(r, 'zbhard')
        plot(r.x, r.zbhard(:, nt), 'g--', 'LineWidth', 1.2, 'DisplayName', 'Hardbottom');
    end
    plot(r.x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Profile + hardbottom'); legend('Location','northwest','FontSize',8);
    grid on; box on;

    ax2 = subplot(1,3,2);
    if isfield(r, 'ALT') && ~isempty(r.ALT)
        imagesc(r.time/86400, r.x, r.ALT);
        set(ax2, 'YDir', 'normal');
        xlabel('Time (days)'); ylabel('Cross-shore (m)');
        title('Active-layer thickness (m)');
        colorbar; colormap(ax2, parula);
    else
        dzb = zf - z0;
        barh_colored(ax2, r.x, dzb);
        xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
        title('Bed-level change'); grid on; box on;
    end

    ax3 = subplot(1,3,3);
    if isfield(r, 'hrms') && ~isempty(r.hrms)
        plot(r.x, r.hrms(:, nt), 'b-', 'LineWidth', 1.5);
    end
    xlabel('Cross-shore distance (m)'); ylabel('H_{rms} (m)');
    title('Wave heights (final)'); grid on; box on;

    if isfield(r, 'has_real_data') && r.has_real_data
        src = 'real KUG data';
    else
        src = 'synthetic';
    end
    sgtitle(sprintf('%s  [%s]', ttl, src), 'FontSize', 11, 'FontWeight', 'bold');
end

function plotdemo_longterm(r, ttl)
% 3-panel: profile comparison (initial/modelled/survey), dzb vs observed, forcing
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    zf = r.zb(:, nt);
    z0 = r.z_initial;
    x  = r.x;

    ax1 = subplot(1,3,1);
    plot(x, z0,                'b-',  'LineWidth', 1.5, 'DisplayName', 'Initial (2004)');
    hold on;
    plot(x, zf,                'r-',  'LineWidth', 1.5, 'DisplayName', 'CSHORE.jl (1 yr)');
    if isfield(r, 'z_survey')
        plot(x, r.z_survey,    'k--', 'LineWidth', 1.2, 'DisplayName', 'Survey (2016)');
    end
    plot(x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Profile: initial / model / survey');
    legend('Location', 'northwest', 'FontSize', 8);
    grid on; box on;

    ax2 = subplot(1,3,2);
    dzb_model = zf - z0;
    barh_colored(ax2, x, dzb_model);
    hold on;
    if isfield(r, 'z_survey')
        dzb_obs = r.z_survey - z0;
        plot(x, dzb_obs, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Observed dz');
        legend('Modelled', 'Observed', 'Location', 'northwest', 'FontSize', 8);
    end
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Bed-level change'); grid on; box on;

    ax3 = subplot(1,3,3);
    if isfield(r, 'hrms') && ~isempty(r.hrms)
        plot(r.x, r.hrms(:, nt), 'b-', 'LineWidth', 1.5);
    end
    xlabel('Cross-shore distance (m)'); ylabel('H_{rms} (m)');
    title('Wave heights (end of sim)'); grid on; box on;

    if isfield(r, 'has_real_data') && r.has_real_data
        src = 'real TUK data';
    else
        src = 'synthetic';
    end
    sgtitle(sprintf('%s  [%s]', ttl, src), 'FontSize', 11, 'FontWeight', 'bold');
end

function plotdemo_nourishment(r, ttl)
% 3-panel: profiles (initial nourished / storm eroded), dzb, wave heights
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    z0 = r.z_initial;  zf = r.zb(:, nt);

    ax1 = subplot(1,3,1);
    fill([r.x; flipud(r.x)], [z0; flipud(zf - 10)], [0.75 0.85 0.95], ...
         'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
    plot(r.x, z0, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Nourished (initial)');
    plot(r.x, zf, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Post-storm (final)');
    plot(r.x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Beach nourishment storm response');
    legend('Location', 'northwest', 'FontSize', 8);
    grid on; box on;

    ax2 = subplot(1,3,2);
    barh_colored(ax2, r.x, zf - z0);
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Erosion / deposition'); grid on; box on;

    ax3 = subplot(1,3,3);
    if isfield(r, 'hrms') && ~isempty(r.hrms)
        plot(r.x, r.hrms(:, nt), 'b-', 'LineWidth', 1.5);
    end
    xlabel('Cross-shore distance (m)'); ylabel('H_{rms} (m)');
    title('Wave heights (storm peak)'); grid on; box on;

    if isfield(r, 'has_real_data') && r.has_real_data
        src = 'FRF survey 771';
    else
        src = 'synthetic';
    end
    sgtitle(sprintf('%s  [%s]', ttl, src), 'FontSize', 11, 'FontWeight', 'bold');
end

function plotdemo_bluff(r, ttl)
% 3-panel: profiles + hardbottom, surface d50, dzb
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    z0 = r.z_initial;  zf = r.zb(:, nt);

    ax1 = subplot(1,3,1);
    plot(r.x, z0, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Initial');
    hold on;
    plot(r.x, zf, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Final');
    if isfield(r, 'zbhard')
        plot(r.x, r.zbhard(:, nt), 'g--', 'LineWidth', 1.2, 'DisplayName', 'Hardbottom');
    end
    plot(r.x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Profile + hardbottom'); legend('Location','northwest','FontSize',8);
    grid on; box on;

    ax2 = subplot(1,3,2);
    if isfield(r, 'd50surface') && ~isempty(r.d50surface)
        plot(r.x, r.d50surface(:, 1)  * 1000, 'b-',  'LineWidth', 1.5, 'DisplayName', 'Initial D50');
        hold on;
        plot(r.x, r.d50surface(:, nt) * 1000, 'r-',  'LineWidth', 1.5, 'DisplayName', 'Final D50');
        xlabel('Cross-shore distance (m)'); ylabel('Surface D_{50} (mm)');
        title('Grain-size sorting'); legend('Location','northeast','FontSize',8);
    else
        barh_colored(ax2, r.x, zf - z0);
        xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
        title('Bed-level change');
    end
    grid on; box on;

    ax3 = subplot(1,3,3);
    barh_colored(ax3, r.x, zf - z0);
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Net erosion / deposition'); grid on; box on;

    if isfield(r, 'has_real_data') && r.has_real_data
        src = 'real KUG data';
    else
        src = 'synthetic';
    end
    sgtitle(sprintf('%s  [%s]', ttl, src), 'FontSize', 11, 'FontWeight', 'bold');
end

function plotdemo_revetment(r, ttl)
% 3-panel: profiles, surface d50, dzb
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', 'Position', [50 80 1050 380]);
    nt = size(r.zb, 2);
    z0 = r.z_initial;  zf = r.zb(:, nt);

    ax1 = subplot(1,3,1);
    fill([r.x; flipud(r.x)], [z0; flipud(zf - 10)], [0.80 0.80 0.80], ...
         'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
    plot(r.x, z0, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Pre-storm');
    plot(r.x, zf, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Post-storm');
    plot(r.x([1 end]), [0 0], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Armor revetment: storm response'); legend('Location','northwest','FontSize',8);
    grid on; box on;

    ax2 = subplot(1,3,2);
    if isfield(r, 'd50surface') && ~isempty(r.d50surface)
        plot(r.x, r.d50surface(:, 1)  * 1000, 'b-',  'LineWidth', 1.5, 'DisplayName', 'Initial D50');
        hold on;
        plot(r.x, r.d50surface(:, nt) * 1000, 'r-',  'LineWidth', 1.5, 'DisplayName', 'Final D50');
        xlabel('Cross-shore distance (m)'); ylabel('Surface D_{50} (mm)');
        title('Grain-size evolution'); legend('Location','northeast','FontSize',8);
    else
        barh_colored(ax2, r.x, zf - z0);
        xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
        title('Bed-level change');
    end
    grid on; box on;

    ax3 = subplot(1,3,3);
    barh_colored(ax3, r.x, zf - z0);
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Net erosion / deposition'); grid on; box on;

    if isfield(r, 'has_real_data') && r.has_real_data
        src = 'NRC GNNA profile';
    else
        src = 'synthetic';
    end
    sgtitle(sprintf('%s  [%s]', ttl, src), 'FontSize', 11, 'FontWeight', 'bold');
end

function barh_colored(ax, x, y)
% Bar chart with blue for accretion, red for erosion.
    pos = y;  pos(y < 0) = 0;
    neg = y;  neg(y > 0) = 0;
    bar(ax, x, pos, 1.0, 'FaceColor', [0.2 0.5 0.9], 'EdgeColor', 'none');
    hold(ax, 'on');
    bar(ax, x, neg, 1.0, 'FaceColor', [0.9 0.3 0.2], 'EdgeColor', 'none');
    plot(ax, x([1 end]), [0 0], 'k-', 'LineWidth', 0.8);
end

% =========================================================================
%  BENCHMARK PLOTS
% =========================================================================

function plotbenchmarkcase(label, sim, refos, refob, refox, swl, ...
                           rmshrms, rmssetup, rmsdzb, rmsumean)
% Four-panel comparison figure for one ERDC benchmark case.

    % Reference quantities
    %   Hrms  = sqrt(8) * col4   (col4 is sigma_eta)
    %   setup: col2 is absolute SWL (tide + surge + setup).  For field cases
    %          the tide level at the final output time differs from the offshore
    %          boundary SWL, so a simple constant subtraction leaves a residual
    %          tidal offset.  We normalize both curves to zero at the offshore
    %          boundary (x = xw(1)) so the plot shows the cross-shore setup
    %          gradient -- the quantity that matters for skill assessment.
    %   dzb:  both FORTRAN and Julia referenced to Julia's initial bed.
    xw      = refos(:, 1);
    fthrms  = sqrt(8) * refos(:, 4);
    ftsetup_abs = refos(:, 2) - swl;             % remove boundary SWL
    xb      = refob(:, 1);
    ftzb    = refob(:, 2);
    ftumean = refox(:, 2);

    % Initial bed (Julia) interpolated onto both grids
    zb0_b = interp1(sim.x, sim.zb(:,1), xb, 'linear', 'extrap');

    % Interpolate Julia final state onto reference grids
    jlhrms  = interp1(sim.x, sim.hrms(:,end),   xw, 'linear', 'extrap');
    jlsetup_abs = interp1(sim.x, sim.wsetup(:,end), xw, 'linear', 'extrap');
    jlumean = interp1(sim.x, sim.umean(:,end),   xw, 'linear', 'extrap');
    jldzb   = interp1(sim.x, sim.zb(:,end),      xb, 'linear', 'extrap') - zb0_b;
    ftdzb   = ftzb - zb0_b;

    % Normalize setup to offshore boundary to remove residual tidal offset.
    % Both curves are set to zero at x = xw(1) so the plot shows the
    % cross-shore gradient of setup rather than the absolute tidal level.
    ftsetup = ftsetup_abs - ftsetup_abs(1);
    jlsetup = jlsetup_abs - jlsetup_abs(1);

    % Colors
    cfort = [0.15 0.15 0.15];   % near-black for FORTRAN
    cjl   = [0.04 0.45 0.70];   % blue for CSHORE.jl
    cbed  = [0.50 0.50 0.50];   % gray for initial bed

    fig = figure('Name', ['ERDC: ' label], 'NumberTitle', 'off', ...
                 'Units', 'normalized', 'Position', [0.05 0.1 0.88 0.78]);

    tlo = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Subtitle with RMS scores
    rmstxt = sprintf('RMS:  H_{rms} = %.3f m   setup = %.3f m   \\Deltaz_b = %.3f m   u_{mean} = %.3f m/s', ...
                     rmshrms, rmssetup, rmsdzb, rmsumean);
    title(tlo, {['\bf' label], rmstxt}, 'FontSize', 11, 'Interpreter', 'tex');

    % ---- Panel 1: Wave height ----------------------------------------
    ax1 = nexttile;
    hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    plot(ax1, xw, fthrms,  '--', 'Color', cfort, 'LineWidth', 1.8, 'DisplayName', 'FORTRAN CSHORE');
    plot(ax1, xw, jlhrms,  '-',  'Color', cjl,   'LineWidth', 1.8, 'DisplayName', 'CSHORE.jl');
    xlabel(ax1, 'Cross-shore distance (m)'); ylabel(ax1, 'H_{rms}  (m)');
    title(ax1, sprintf('Wave Height   [RMS = %.3f m]', rmshrms));
    legend(ax1, 'Location', 'best', 'FontSize', 9);
    set(ax1, 'FontSize', 10);

    % ---- Panel 2: Wave setup -----------------------------------------
    ax2 = nexttile;
    hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    plot(ax2, xw, ftsetup, '--', 'Color', cfort, 'LineWidth', 1.8, 'DisplayName', 'FORTRAN CSHORE');
    plot(ax2, xw, jlsetup, '-',  'Color', [0.85 0.20 0.10], 'LineWidth', 1.8, 'DisplayName', 'CSHORE.jl');
    yline(ax2, 0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    xlabel(ax2, 'Cross-shore distance (m)'); ylabel(ax2, '\eta_{setup} - \eta_{offshore}  (m)');
    title(ax2, sprintf('Wave Setup (normalized to offshore)   [RMS = %.3f m]', rmssetup));
    legend(ax2, 'Location', 'best', 'FontSize', 9);
    set(ax2, 'FontSize', 10);

    % ---- Panel 3: Bed elevation change --------------------------------
    ax3 = nexttile;
    hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    plot(ax3, xb, zeros(size(xb)), '-', 'Color', cbed,   'LineWidth', 1.2, 'DisplayName', 'No change');
    plot(ax3, xb, ftdzb,           '--','Color', cfort,  'LineWidth', 1.8, 'DisplayName', 'FORTRAN CSHORE');
    plot(ax3, xb, jldzb,           '-', 'Color', [0.13 0.60 0.25], 'LineWidth', 1.8, 'DisplayName', 'CSHORE.jl');
    yline(ax3, 0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    xlabel(ax3, 'Cross-shore distance (m)'); ylabel(ax3, '\Deltaz_b  (m)');
    title(ax3, sprintf('Bed Elevation Change   [RMS = %.3f m]', rmsdzb));
    legend(ax3, 'Location', 'best', 'FontSize', 9);
    set(ax3, 'FontSize', 10);

    % ---- Panel 4: Mean cross-shore velocity ---------------------------
    ax4 = nexttile;
    hold(ax4, 'on'); grid(ax4, 'on'); box(ax4, 'on');
    plot(ax4, xw, ftumean, '--', 'Color', cfort,          'LineWidth', 1.8, 'DisplayName', 'FORTRAN CSHORE');
    plot(ax4, xw, jlumean, '-',  'Color', [0.60 0.10 0.60], 'LineWidth', 1.8, 'DisplayName', 'CSHORE.jl');
    yline(ax4, 0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    xlabel(ax4, 'Cross-shore distance (m)'); ylabel(ax4, 'u_{mean}  (m/s)');
    title(ax4, sprintf('Mean Cross-Shore Velocity   [RMS = %.3f m/s]', rmsumean));
    legend(ax4, 'Location', 'best', 'FontSize', 9);
    set(ax4, 'FontSize', 10);

    drawnow;
end

function plotbenchmarksummary(results)
% Summary bar chart of RMS errors across all benchmark cases.

    ok  = [results.ok];
    res = results(ok);
    if isempty(res); return; end

    names   = strrep({res.name}, ' ', '\n');
    hrms_v  = [res.rmshrms];
    setup_v = [res.rmssetup];
    dzb_v   = [res.rmsdzb];
    umean_v = [res.rmsumean];

    nc = length(res);
    xpos = 1:nc;

    figure('Name', 'ERDC Benchmark Summary', 'NumberTitle', 'off', ...
           'Units', 'normalized', 'Position', [0.05 0.1 0.88 0.55]);

    tlo = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tlo, '\bfERDC USACE Benchmark Summary  --  CSHORE.jl vs FORTRAN CSHORE', ...
          'FontSize', 12, 'Interpreter', 'tex');

    % ---- Left: Hydrodynamics (Hrms + setup) --------------------------
    ax1 = nexttile;
    hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    b1 = bar(ax1, xpos - 0.2, hrms_v,  0.35, 'FaceColor', [0.04 0.45 0.70], 'EdgeColor', 'none');
    b2 = bar(ax1, xpos + 0.2, setup_v, 0.35, 'FaceColor', [0.85 0.20 0.10], 'EdgeColor', 'none');
    hl1 = plot(ax1, [0.5 nc+0.5], [0.05 0.05], '--k', 'LineWidth', 1.4);
    caselabels = {res.name};
    ax1.XTick = xpos;  ax1.XTickLabel = caselabels;  ax1.FontSize = 9;
    xtickangle(ax1, 20);
    ylabel(ax1, 'RMS Error (m)');
    title(ax1, 'Hydrodynamics');
    legend(ax1, [b1 b2 hl1], {'H_{rms}', '\eta_{setup}', 'H_{rms} pass threshold'}, ...
           'Location', 'northwest', 'FontSize', 9);

    % ---- Right: Morphology (dzb + umean) -----------------------------
    ax2 = nexttile;
    hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    b3 = bar(ax2, xpos - 0.2, dzb_v,   0.35, 'FaceColor', [0.13 0.60 0.25], 'EdgeColor', 'none');
    b4 = bar(ax2, xpos + 0.2, umean_v, 0.35, 'FaceColor', [0.60 0.10 0.60], 'EdgeColor', 'none');
    hl2 = plot(ax2, [0.5 nc+0.5], [0.10 0.10], '--k', 'LineWidth', 1.4);
    hl3 = plot(ax2, [0.5 nc+0.5], [0.15 0.15], ':k',  'LineWidth', 1.4);
    ax2.XTick = xpos;  ax2.XTickLabel = caselabels;  ax2.FontSize = 9;
    xtickangle(ax2, 20);
    ylabel(ax2, 'RMS Error (m or m/s)');
    title(ax2, 'Morphology & Currents');
    legend(ax2, [b3 b4 hl2 hl3], {'\Deltaz_b', 'u_{mean}', '\Deltaz_b threshold', 'u_{mean} threshold'}, ...
           'Location', 'northwest', 'FontSize', 9);

    drawnow;
end

% =========================================================================
%  PLOTTING
% =========================================================================

function plotstandard(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    plot(r.x, r.hrmsfinal, 'b', 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('H{rms} (m)'); title('Wave height');

    nexttile; hold on; grid on;
    plot(r.x, r.setupfinal, 'r', 'LineWidth', 1.5);
    yline(0, 'k--'); xlabel('x (m)'); ylabel('\eta (m)'); title('Wave setup');

    nexttile; hold on; grid on;
    plot(r.x, r.umeanfinal, 'm', 'LineWidth', 1.5);
    yline(0, 'k--'); xlabel('x (m)'); ylabel('u (m/s)'); title('Mean cross-shore velocity');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:, 1),   'k--', 'LineWidth', 1, 'DisplayName', 'Initial');
    plot(r.x, r.zbfinal,   'b',   'LineWidth', 1.5, 'DisplayName', 'Final');
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed profile');

    sgtitle(ttl);
end

function plotmultifraction(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:,1),   'k--', 'DisplayName', 'Initial');
    plot(r.x, r.zbfinal,  'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed evolution');

    if isfield(r, 'd50surface')
        nexttile; hold on; grid on;
        plot(r.x, r.d50surface(:,1)*1e3,   'k--', 'DisplayName', 't=0');
        plot(r.x, r.d50surface(:,end)*1e3, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
        legend; xlabel('x (m)'); ylabel('d{50} (mm)'); title('Surface grain size');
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
        legend; xlabel('x (m)'); ylabel('q{bx} (m^2/s)'); title('Bedload by fraction');

        nexttile; hold on; grid on;
        for k = 1:nf
            plot(r.x, r.qsx(:, end, k), 'Color', colors(k,:), 'LineWidth', 1.5, ...
                 'DisplayName', labels{min(k,length(labels))});
        end
        legend; xlabel('x (m)'); ylabel('q{sx} (m^2/s)'); title('Suspended load by fraction');
    end

    sgtitle(ttl);
end

function plotprovenance(r, ttl)
    if ~isfield(r, 'bedmasssource'); return; end
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(1, 2, 'TileSpacing', 'compact');

    % Source fraction at final time in active layer
    srctotal = sum(r.bedmasssource(:, end, 1, :, :), 4);   % sum over fractions
    fracsrc1 = r.bedmasssource(:, end, 1, :, 1) ./ max(srctotal, 1e-12);

    nexttile; hold on; grid on;
    plot(r.x, fracsrc1, 'b', 'LineWidth', 1.5);
    yline(0.5, 'k--');
    xlabel('x (m)'); ylabel('Fraction from offshore source');
    title('Offshore source fraction at final time');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:,1),  'k--', 'DisplayName', 'Initial');
    plot(r.x, r.zbfinal, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed change');

    sgtitle(ttl);
end

function plotthermal(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    if isfield(r, 'ALT')
        nexttile; hold on; grid on;
        plot(r.x, r.ALT(:, end), 'r', 'LineWidth', 1.5);
        xlabel('x (m)'); ylabel('ALT (m)'); title('Active-layer thickness (final)');
    end

    if isfield(r, 'zbhard')
        nexttile; hold on; grid on;
        plot(r.x, r.zb(:,1),      'k--', 'DisplayName', 'Initial bed');
        plot(r.x, r.zbfinal,     'b',   'DisplayName', 'Final bed',   'LineWidth', 1.5);
        plot(r.x, r.zbhard(:,end), 'r--', 'DisplayName', 'Hardbottom', 'LineWidth', 1);
        legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed and hardbottom');
    end

    nexttile; hold on; grid on;
    dzb = r.zbfinal - r.zb(:,1);
    plot(r.x, dzb, 'm', 'LineWidth', 1.5);
    yline(0, 'k--');
    xlabel('x (m)'); ylabel('\Deltazb (m)'); title('Bed-level change');

    nexttile; hold on; grid on;
    plot(r.x, r.hrmsfinal, 'b', 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('H{rms} (m)'); title('Wave height (final)');

    sgtitle(ttl);
end

function plotaeolian(r, ttl)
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
    plot(r.x, r.zbfinal,  'r',   'LineWidth', 2,   'DisplayName', 'Final');
    colorbar; clim([0 1]); xlabel('x (m)'); ylabel('z (m)');
    title('Profile evolution (coloured by time)');
    legend;

    nexttile; hold on; grid on;
    dzb = r.zbfinal - r.zb(:,1);
    bar(r.x, dzb, 'FaceColor', [0.3 0.6 0.9], 'EdgeColor', 'none');
    yline(0, 'k');
    xlabel('x (m)'); ylabel('\Deltazb (m)'); title('Net bed change');

    sgtitle(ttl);
end

function plotarctic(r, ttl)
    figure('Name', ttl, 'NumberTitle', 'off');
    tiledlayout(2, 3, 'TileSpacing', 'compact');

    nexttile; hold on; grid on;
    plot(r.x, r.zb(:,1),  'k--', 'DisplayName', 'Initial');
    plot(r.x, r.zbfinal, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
    if isfield(r, 'zbhard')
        plot(r.x, r.zbhard(:,end), 'r--', 'DisplayName', 'Hardbottom');
    end
    legend; xlabel('x (m)'); ylabel('z (m)'); title('Bed profile');

    if isfield(r, 'ALT')
        nexttile; hold on; grid on;
        plot(r.x, r.ALT(:,end), 'r', 'LineWidth', 1.5);
        xlabel('x (m)'); ylabel('ALT (m)'); title('Active-layer thickness');
    end

    if isfield(r, 'd50surface')
        nexttile; hold on; grid on;
        plot(r.x, r.d50surface(:,1)*1e3,   'k--', 'DisplayName', 'Initial');
        plot(r.x, r.d50surface(:,end)*1e3, 'b',   'DisplayName', 'Final', 'LineWidth', 1.5);
        legend; xlabel('x (m)'); ylabel('d{50} (mm)'); title('Surface grain size');
    end

    nexttile; hold on; grid on;
    plot(r.x, r.hrmsfinal, 'b', 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('H{rms} (m)'); title('Wave height');

    nexttile; hold on; grid on;
    dzb = r.zbfinal - r.zb(:,1);
    plot(r.x, dzb, 'm', 'LineWidth', 1.5); yline(0, 'k--');
    xlabel('x (m)'); ylabel('\Deltazb (m)'); title('Net bed change');

    nexttile; hold on; grid on;
    plot(r.x, r.umeanfinal, 'm', 'LineWidth', 1.5); yline(0, 'k--');
    xlabel('x (m)'); ylabel('u (m/s)'); title('Mean velocity');

    sgtitle(ttl);
end

% =========================================================================
%  JULIA EXECUTION
% =========================================================================

function writejuliarunner(runnerpath, tomlfile, ncfile)
% Write a Julia script that reads a .cshore TOML and saves NetCDF.

    fid = fopen(runnerpath, 'w');
    fprintf(fid, '# Auto-generated by cshore_jl.m -- do not edit\n');
    fprintf(fid, 'using CSHORE\n\n');

    fprintf(fid, 'tomlpath = raw"%s"\n', strrep(tomlfile, '\', '/'));
    fprintf(fid, 'ncpath   = raw"%s"\n\n', strrep(ncfile,  '\', '/'));

    fprintf(fid, 'cfg = read_cshorejl(tomlpath)\n\n');

    fprintf(fid, 'provcfg = nothing\n');
    fprintf(fid, 'try\n');
    fprintf(fid, '    import TOML\n');
    fprintf(fid, '    d = TOML.parsefile(tomlpath)\n');
    fprintf(fid, '    provd = get(d, "provenance", nothing)\n');
    fprintf(fid, '    if provd !== nothing && get(provd, "active", false)\n');
    fprintf(fid, '        srcfile = joinpath(dirname(tomlpath), provd["source_file"])\n');
    fprintf(fid, '        names = get(provd, "source_names", nothing)\n');
    fprintf(fid, '        provcfg = ProvenanceConfig(srcfile; source_names=names)\n');
    fprintf(fid, '    end\n');
    fprintf(fid, 'catch; end\n\n');

    fprintf(fid, 'run_simulation!(cfg;\n');
    fprintf(fid, '    outfile            = ncpath,\n');
    fprintf(fid, '    output_interval_s  = 0.0,\n');
    fprintf(fid, '    write_composition  = true,\n');
    fprintf(fid, '    write_T_profile    = true,\n');
    fprintf(fid, '    write_transport    = true,\n');
    fprintf(fid, '    provenance         = provcfg)\n');
    fclose(fid);
end

function writejuliarunner_infile(runnerpath, infilepath, ncfile)
% Write a Julia script that reads a FORTRAN infile directly (no TOML conversion).
% Julia's read_infile handles all ERDC/standard format variants correctly.

    fid = fopen(runnerpath, 'w');
    fprintf(fid, '# Auto-generated by cshore_jl.m -- do not edit\n');
    fprintf(fid, 'using CSHORE\n\n');

    fprintf(fid, 'inpath = raw"%s"\n', strrep(infilepath, '\', '/'));
    fprintf(fid, 'ncpath = raw"%s"\n\n', strrep(ncfile,   '\', '/'));

    fprintf(fid, 'cfg = read_infile(inpath)\n\n');

    fprintf(fid, 'run_simulation!(cfg;\n');
    fprintf(fid, '    outfile            = ncpath,\n');
    fprintf(fid, '    output_interval_s  = 0.0,\n');
    fprintf(fid, '    write_composition  = true,\n');
    fprintf(fid, '    write_T_profile    = true,\n');
    fprintf(fid, '    write_transport    = true)\n');
    fclose(fid);
end

function juliaexec(runnerjl, opts)
% Execute a Julia script, either via the julia CLI or a compiled executable.

    if isfield(opts, 'exe') && ~isempty(opts.exe)
        % Compiled executable: expects the runner .jl path as argument
        cmd = sprintf('"%s" "%s"', opts.exe, runnerjl);
    else
        proj = '';
        if isfield(opts, 'juliaproject') && ~isempty(opts.juliaproject)
            proj = sprintf('--project="%s"', opts.juliaproject);
        else
            % Auto-detect: look for Project.toml in cshorejl.m's directory and parents
            projroot = findjuliaproject();
            if ~isempty(projroot)
                proj = sprintf('--project="%s"', projroot);
            end
        end
        cmd = sprintf('"%s" %s "%s"', opts.juliaexe, proj, runnerjl);
    end

    if opts.verbose
        fprintf('  Running: %s\n', cmd);
    end

    [status, output] = system(cmd);
    if status ~= 0
        error('cshorejl: Julia execution failed (exit %d):\n%s', status, output);
    end
    if opts.verbose && ~isempty(strtrim(output))
        fprintf('%s\n', output);
    end
end

function root = findjuliaproject()
% Walk up from this file's directory to find the nearest Project.toml.
    here = fileparts(mfilename('fullpath'));
    root = '';
    d = here;
    for k = 1:6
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

function s = tomlstruct()
    s = struct();
end

function s = set(s, dotpath, val)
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

function writetoml(path, s)
% Write a nested struct as a TOML file.
    fid = fopen(path, 'w');
    fields = fieldnames(s);
    % Scalar top-level entries first
    for i = 1:length(fields)
        f = fields{i};
        v = s.(f);
        if ~isstruct(v)
            tomlwriteval(fid, f, v, '');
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
                tomlwriteval(fid, sf{j}, v.(sf{j}), '');
            end
        end
    end
    fclose(fid);
end

function tomlwriteval(fid, key, val, indent)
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

function tomlcomment(fid, txt)
    fprintf(fid, '# %s\n', txt);
end

function tomlint(fid, key, val)
    fprintf(fid, '%s = %d\n', key, val);
end

function tomlfloat(fid, key, val)
    fprintf(fid, '%s = %.10g\n', key, val);
end

% =========================================================================
%  DEMO: MULTIFRACTION TUNDRA-BLUFF
% =========================================================================

function result = cshoredemo_multifracbluff(opts)
% CSHOREDEMO_MULTIFRACBLUFF  Hypothetical 5-year Arctic tundra-bluff,
%                             5-fraction multisediment + thermal + provenance.
%
% Translates multifraction_demo_hypothetical.jl into the MATLAB demo
% framework.  Builds a 2500 m synthetic Arctic tundra-bluff profile from
% scratch and runs a 5-year (quarterly output) simulation with:
%   5 grain sizes: silt, VFS, fine sand, med sand, gravel
%   Spatially-varying initial composition keyed to initial elevation
%   4 provenance source regions (deep / nearshore / bluff / tundra)
%   Thermal permafrost submodel  (nz=100, dz=0.05 m, T_init=-2 degC)
%   Thermally-gated slope diffusion
%
% OPTIONAL: opts.tuktoyaktuk_dir = '/path/to/Canada/Tuktoyaktuk'
%   Uses real TUK 2004-2009 forcing if available.
%   Falls back to synthetic Arctic forcing otherwise.
% Options: iprofl=1, isedav=-1, iover=1, iwcint=0,
%          multifraction (5 fracs), thermal, diffusion, provenance

    if nargin < 1; opts = defaultopts(); end
    if opts.verbose
        fprintf(['\n--- Demo: multifracbluff -- hypothetical Arctic tundra-bluff' ...
                 ' (5-fraction, 5-year) ---\n']);
    end

    outdir = fullfile(opts.outdir, 'multifracbluff');
    ensuredir(outdir);
    toml   = fullfile(outdir, 'multifracbluff.cshore');

    % ---- Profile: 2500 m piecewise-linear Arctic bluff (DX=2.5 m) --------
    DX = 2.5;
    x  = (0 : DX : 2500)';
    z  = arrayfun(@profile_z_bluff, x);
    n_x = length(x);

    % ---- 5 grain-size fractions (m) --------------------------------------
    grain_sizes = [0.01e-3, 0.063e-3, 0.1e-3, 0.20e-3, 2.0e-3];
    n_frac = 5;

    % Initial sediment composition keyed to elevation
    DEEP_FRACS  = [0.00, 0.00, 0.55, 0.35, 0.10]; % deep: fine/med sand + gravel
    BEACH_FRACS = [0.00, 0.00, 0.05, 0.55, 0.40]; % beach: med sand + gravel
    BLUFF_FRACS = [0.55, 0.35, 0.07, 0.03, 0.00]; % bluff: silt + VFS dominated

    fracs_spatial = zeros(n_x, n_frac);
    for i = 1:n_x
        zi = z(i);
        if zi < -2.0
            row = DEEP_FRACS;
        elseif zi < 0.0
            t_blend = (zi + 2.0) / 2.0;    % 0=deep, 1=beach
            row = (1-t_blend)*DEEP_FRACS + t_blend*BEACH_FRACS;
        elseif zi < 1.5
            row = BEACH_FRACS;
        else
            row = BLUFF_FRACS;
        end
        rs = sum(row);
        if rs > 0; row = row / rs; end
        fracs_spatial(i,:) = row;
    end

    % ---- Provenance source regions ----------------------------------------
    %   1 = Deep offshore  (x < 1500 m)
    %   2 = Nearshore/beach (1500 <= x < 1800 m)
    %   3 = Bluff face     (1800 <= x < 1860 m)
    %   4 = Tundra plateau (x >= 1860 m)
    prov_labels  = {'Deep offshore', 'Nearshore / beach', 'Bluff face', 'Tundra'};
    source_mask  = ones(n_x, 1, 'int32');
    for i = 1:n_x
        if     x(i) >= 1860; source_mask(i) = 4;
        elseif x(i) >= 1800; source_mask(i) = 3;
        elseif x(i) >= 1500; source_mask(i) = 2;
        else;                 source_mask(i) = 1;
        end
    end

    % ---- Load forcing (5 years = 43800 h) --------------------------------
    n_years = 20;
    [forcing, has_real] = loadtukforcing(opts, n_years);
    nt = length(forcing.t);

    % Seasonal thermal BCs (same formula as Julia demo)
    doy_vec = mod(floor(forcing.t / 86400), 365) + 1;
    Tair    = 5+5 + 10 * sin(2*pi*(doy_vec - 100)/365);
    Twater  = 0.796 * Tair + 1.83;
    Twater  = min(12, max(-1.8, Twater));
    Twater(Tair <= 0) = -1.8;

    % ---- Write input files -----------------------------------------------
    writecsv(fullfile(outdir, 'bathy.csv'), {'x','z'}, [x, z]);
    writecsv(fullfile(outdir, 'waves.csv'), {'time','hrms','tp','swl'}, ...
             [forcing.t, forcing.hrms, forcing.tp, forcing.swl]);
    writecsv(fullfile(outdir, 'thermalbc.csv'), {'time','Tair','Twater'}, ...
             [forcing.t, Tair, Twater]);

    % Spatially-varying fractions CSV: n_x rows, n_frac columns (no units)
    writecsv(fullfile(outdir, 'fracs_spatial.csv'), ...
             {'f_silt','f_VFS','f_finesand','f_medsand','f_gravel'}, ...
             fracs_spatial);

    % Provenance mask CSV: one integer per grid node
    fid = fopen(fullfile(outdir, 'prov_mask.csv'), 'w');
    fprintf(fid, 'source_idx\n');
    fprintf(fid, '%d\n', source_mask);
    fclose(fid);

    % ---- Build TOML -------------------------------------------------------
    s = tomlstruct();
    s = set(s, 'options.iprofl',   1);
    s = set(s, 'options.isedav',  -1);   % hardbottom supply-limited (permafrost)
    s = set(s, 'options.iover',    1);
    s = set(s, 'options.iwcint',   0);   % wave-current interaction off
    s = set(s, 'breaker_delay',    0.0); % no breaker onset smoothing
    s = set(s, 'grid.dx',          DX);
    s = set(s, 'gamma',            0.8);
    s = set(s, 'facSK',            0.0);
    s = set(s, 'max_dzb_per_step', 0.02);

    % Bulk sediment properties (representative of mixed Arctic beach)
    s = set(s, 'sediment.d50',     0.1e-3);
    s = set(s, 'sediment.sg',      2.65);
    s = set(s, 'sediment.sporo',   0.40);
    s = set(s, 'sediment.effb',    0.005);
    s = set(s, 'sediment.efff',    0.010);
    s = set(s, 'sediment.slp',     0.5);
    s = set(s, 'sediment.blp',     1e-3);
    s = set(s, 'sediment.tanphi',  0.630);

    s = set(s, 'bathymetry.file',  'bathy.csv');
    s = set(s, 'boundary.bc_file', 'waves.csv');

    % Multifraction
    s = set(s, 'multifraction.grain_sizes',               grain_sizes);
    s = set(s, 'multifraction.initial_fractions',         [0.20, 0.20, 0.20, 0.20, 0.20]);
    s = set(s, 'multifraction.fractions_file',            'fracs_spatial.csv');
    s = set(s, 'multifraction.nlayers',                   3);
    s = set(s, 'multifraction.layer_thickness',           0.10);
    s = set(s, 'multifraction.porosity',                  0.40);
    s = set(s, 'multifraction.transport_formula',         'original');
    s = set(s, 'multifraction.use_size_dependent_shields', true);
    s = set(s, 'multifraction.n_pickup_smooth',           50);
    s = set(s, 'multifraction.n_composition_smooth',      5);

    % Thermal permafrost submodel
    s = set(s, 'thermal.active',          true);
    s = set(s, 'thermal.nz',              100);
    s = set(s, 'thermal.dz',              0.05);
    s = set(s, 'thermal.Tinit',          -2.0);
    s = set(s, 'thermal.Tlower',        -15.0);
    s = set(s, 'thermal.moisture',        0.70);
    s = set(s, 'thermal.kfrozen',         2.0);
    s = set(s, 'thermal.kthawed',         1.2);
    s = set(s, 'thermal.alt_min',         0.3);
    s = set(s, 'thermal.alt_max',         1.5);
    s = set(s, 'thermal.thermal_bc_file', 'thermalbc.csv');

    % Thermally-gated slope diffusion
    s = set(s, 'diffusion.active',          true);
    s = set(s, 'diffusion.Dbase',           0.0008);
    s = set(s, 'diffusion.slope_exponent',  2.0);
    s = set(s, 'diffusion.thermalcontrol',  true);
    s = set(s, 'diffusion.thaw_threshold',  0.05);

    writetoml(toml, s);

    % ---- Write custom Julia runner with quarterly snapshots ---------------
    runner  = fullfile(outdir, 'run_multifracbluff.jl');
    ncfile  = fullfile(outdir, 'multifracbluff.nc');
    prov_maskfile = fullfile(outdir, 'prov_mask.csv');
    out_interval  = 90 * 86400;   % quarterly = 90 days in seconds
    writejuliarunner_multifrac(runner, toml, ncfile, out_interval, ...
                                prov_maskfile, prov_labels);

    % ---- Execute ---------------------------------------------------------
    juliaexec(runner, opts);

    result = cshorereadnc(ncfile);
    result.x_profile    = x;
    result.z_initial    = z;
    result.has_real_data = has_real;
    result.grain_sizes  = grain_sizes;
    result.n_frac       = n_frac;
    result.prov_labels  = prov_labels;
    result.source_mask  = double(source_mask);
    result.ncfile       = ncfile;
    result.outdir       = outdir;

    if opts.plot
        plotdemo_multifracbluff(result, ...
            'Hypothetical Arctic tundra-bluff');
    end
end

% -------------------------------------------------------------------------

function z = profile_z_bluff(xi)
% Piecewise-linear Arctic tundra-bluff elevation profile.
% Mirrors multifraction_demo_hypothetical.jl geometry exactly.
%   Deep shoreface  x = 0–1500 m:   z = -20 → -2 m  (1:83)
%   Nearshore       x = 1500–1700 m: z = -2 → 0 m
%   Beach face      x = 1700–1760 m: z =  0 → 1 m
%   Berm flat       x = 1760–1800 m: z =  1 m
%   Bluff face      x = 1800–1860 m: z =  1 → 9 m   (1:7.5)
%   Tundra plateau  x >= 1860 m:     z =  9 m
    if     xi < 1500; z = -20.0 + 18.0/1500.0 * xi;
    elseif xi < 1700; z = -2.0  +  2.0/200.0  * (xi - 1500.0);
    elseif xi < 1760; z = (xi - 1700.0) / 60.0;
    elseif xi < 1800; z = 1.0;
    elseif xi < 1860; z = 1.0 + 8.0/60.0 * (xi - 1800.0);
    else;             z = 9.0;
    end
end

% -------------------------------------------------------------------------

function [forcing, has_real] = loadtukforcing(opts, n_years)
% LOADTUKFORCING  Load N years of Tuktoyaktuk hourly wave forcing.
%
%   [forcing, has_real] = loadtukforcing(opts, n_years)
%
%   Returns a struct with fields t (s), hrms (m), tp (s), swl (m).
%   Applies 0.90 shoaling scale factor (Hs at -20 m depth) matching
%   the Julia demo.  Falls back to synthetic Arctic forcing if the
%   Tuktoyaktuk data directory is not set or not found.
%
%   n_years  — number of years to load (default 5; max available ≈ 21)

    if nargin < 2; n_years = 5; end

    has_real = false;
    tuk_dir  = '';
    if isfield(opts, 'tuktoyaktuk_dir') && ~isempty(opts.tuktoyaktuk_dir) ...
            && exist(opts.tuktoyaktuk_dir, 'dir')
        tuk_dir = opts.tuktoyaktuk_dir;
    end

    forcepath = '';
    if ~isempty(tuk_dir)
        forcepath = fullfile(tuk_dir, 'CSHORE', 'forcing_hourly.csv');
    end

    if ~isempty(forcepath) && exist(forcepath, 'file') == 2
        % --- Real TUK forcing -------------------------------------------
        n_request = n_years * 365 * 24;
        n_avail   = countlines(forcepath) - 1;    % subtract header line
        n_use     = min(n_request, n_avail);

        if isfield(opts,'verbose') && opts.verbose
            fprintf('  TUK forcing: requesting %d h, using %d h (%.1f yr)\n', ...
                    n_request, n_use, n_use/8760);
        end

        % Read only the needed rows to avoid loading ~184k rows into RAM
        F = readtable(forcepath, 'TextType', 'string');
        F = F(1:n_use, :);

        % Columns: time, water_level_m, swh, mwp, mwd, wind_speed, wind_dir, u10, v10
        t_dt  = datetime(F.time, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
        t_sec = seconds(t_dt - t_dt(1));

        swh = double(F.swh);
        mwp = double(F.mwp);
        wl  = double(F.water_level_m);

        % Clean NaN / unphysical values
        swh(~isfinite(swh) | swh < 0) = 0.0;
        mwp(~isfinite(mwp) | mwp < 2) = 6.0;
        wl(~isfinite(wl))              = 0.0;

        % Depth-correction factor (as in Julia demo): Hs at -20 m ≈ 0.90 * offshore
        swh = swh * 0.90;

        forcing.t    = t_sec;
        forcing.hrms = swh / sqrt(2);
        forcing.tp   = mwp;
        forcing.swl  = wl;
        has_real = true;

    else
        % --- Synthetic Arctic forcing -----------------------------------
        if isfield(opts,'verbose') && opts.verbose
            fprintf('  [INFO] TUK forcing not found -- using synthetic Arctic forcing\n');
            fprintf('         Set opts.tuktoyaktuk_dir to use real data.\n');
        end

        n_h  = n_years * 365 * 24 + 1;
        t    = (0 : n_h-1)' * 3600.0;    % hourly seconds
        doy  = mod(floor(t / 86400), 365) + 1;
        ph   = 2*pi*(doy - 100)/365;

        % Seasonal wave climate: larger storms in autumn/winter
        Hs   = max(0, 0.8 + 0.6 * sin(ph + pi));   % 0-1.4 m
        Tp   = 5 + 3 * sin(ph + pi);
        swl  = 0.25 * sin(ph) + 0.12 * sin(4*pi*t/44712);   % tide-like

        forcing.t    = t;
        forcing.hrms = Hs / sqrt(2);
        forcing.tp   = Tp;
        forcing.swl  = swl;
    end
end

% -------------------------------------------------------------------------

function writejuliarunner_multifrac(runnerpath, tomlfile, ncfile, ...
                                     out_interval_s, prov_maskfile, prov_labels)
% Write a Julia runner for multi-fraction bluff simulation with:
%   - Quarterly (or custom interval) output snapshots
%   - Provenance tracking loaded from a CSV mask file + label list
%   - write_composition=true, write_T_profile=false (keep output lean)

    fid = fopen(runnerpath, 'w');
    fprintf(fid, '# Auto-generated by cshore_jl.m (multifracbluff) -- do not edit\n');
    fprintf(fid, 'using CSHORE\n\n');

    fprintf(fid, 'tomlpath      = raw"%s"\n', strrep(tomlfile,     '\', '/'));
    fprintf(fid, 'ncpath        = raw"%s"\n', strrep(ncfile,       '\', '/'));
    fprintf(fid, 'prov_maskpath = raw"%s"\n\n', strrep(prov_maskfile, '\', '/'));

    % Embed provenance labels as a Julia vector literal
    lbls = strjoin(cellfun(@(l) ['"' l '"'], prov_labels, 'UniformOutput', false), ', ');
    fprintf(fid, 'prov_labels = [%s]\n\n', lbls);

    fprintf(fid, 'cfg = read_cshorejl(tomlpath)\n\n');

    % Read integer mask from CSV (single column, optional header)
    fprintf(fid, '# -- Build provenance config from mask CSV ---\n');
    fprintf(fid, 'lines = filter(!isempty, strip.(readlines(prov_maskpath)))\n');
    fprintf(fid, 'has_hdr = !isnothing(match(r"[a-zA-Z]", lines[1]))\n');
    fprintf(fid, 'data_lines = has_hdr ? lines[2:end] : lines\n');
    fprintf(fid, 'source_mask = parse.(Int, data_lines)\n');
    fprintf(fid, 'provcfg = ProvenanceConfig(prov_labels, source_mask)\n\n');

    fprintf(fid, 'run_simulation!(cfg;\n');
    fprintf(fid, '    outfile           = ncpath,\n');
    fprintf(fid, '    output_interval_s = %.1f,\n', out_interval_s);
    fprintf(fid, '    write_composition = true,\n');
    fprintf(fid, '    write_T_profile   = false,\n');
    fprintf(fid, '    write_transport   = false,\n');
    fprintf(fid, '    provenance        = provcfg)\n');
    fclose(fid);
end

% -------------------------------------------------------------------------

function plotdemo_multifracbluff(r, ttl)
% 4-panel figure:
%   (a) Profile snapshots colored by year
%   (b) Surface D50 Hovmoller (imagesc, log10 scale)
%   (c) Net bed-level change (barh_colored)
%   (d) Bluff+tundra provenance fraction Hovmoller (imagesc)
%
%   Reads bed_mass and bed_mass_source directly from r.ncfile when
%   cshorereadnc has not pre-loaded them (field names bedmass /
%   bedmasssource are populated automatically by cshorereadnc if
%   the NetCDF was written with write_composition=true).

    ncfile = '';
    if isfield(r, 'ncfile'); ncfile = r.ncfile; end

    x   = r.x;
    t_s = r.time;
    zb  = r.zb;        % [nx, nt]
    z0  = r.z_initial;
    nx  = length(x);
    nt  = length(t_s);

    t_yr = t_s / (365 * 86400);  % convert seconds → years

    % ---- Snapshot colours -----------------------------------------------
    snap_yrs = linspace(0, max(t_yr), min(6, nt));
    snap_idx = arrayfun(@(y) find(abs(t_yr - y) == min(abs(t_yr - y)), 1), snap_yrs);
    snap_idx = unique(snap_idx, 'stable');
    n_snap   = length(snap_idx);
    snap_cmap = parula(n_snap + 2);   % parula shades for time progression

    % ---- Surface D50 (mm) -----------------------------------------------
    % Prefer r.d50surface if populated; else compute from bedmass
    d50_surf = [];
    if isfield(r, 'd50surface') && ~isempty(r.d50surface)
        d50_surf = r.d50surface * 1000;   % m → mm

    elseif isfield(r, 'bedmass') && ~isempty(r.bedmass)
        % bedmass: [nx, nlayer, nfrac, nt] — use surface layer (layer 1, index 1)
        bm = r.bedmass;       % [nx, nlayer, nfrac, nt]
        if isfield(r, 'grain_sizes') && ~isempty(r.grain_sizes)
            gs_mm = r.grain_sizes * 1000;
        else
            gs_mm = logspace(-2, 1, size(bm,3));  % fallback
        end
        nf = size(bm, 3);
        d50_surf = zeros(nx, nt);
        for it = 1:nt
            for j = 1:nx
                row = squeeze(bm(j, 1, :, it));   % [nfrac]
                total = sum(row) + 1e-12;
                fv = max(row, 0) / total;
                cum = cumsum(fv);
                if cum(end) < 0.5
                    d50_surf(j,it) = gs_mm(end);
                elseif cum(1) > 0.5
                    d50_surf(j,it) = gs_mm(1);
                else
                    k = find(cum >= 0.5, 1);
                    if k > 1
                        t_i = (0.5 - cum(k-1)) / max(cum(k) - cum(k-1), 1e-10);
                        d50_surf(j,it) = gs_mm(k-1) + t_i*(gs_mm(k) - gs_mm(k-1));
                    else
                        d50_surf(j,it) = gs_mm(1);
                    end
                end
            end
        end

    elseif ~isempty(ncfile) && exist(ncfile, 'file') == 2
        % Last resort: try to read d50_surface directly from NetCDF
        vnames = {ncinfo(ncfile).Variables.Name};
        if ismember('d50_surface', vnames)
            d50_surf = double(ncread(ncfile, 'd50_surface')) * 1000;
        end
    end

    % ---- Bluff+tundra provenance fraction --------------------------------
    % bedmasssource: [nx, nfrac, nsrc, nt] — summed over fractions, sources 3+4
    bluff_frac = [];
    if isfield(r, 'bedmasssource') && ~isempty(r.bedmasssource)
        bms = r.bedmasssource;    % [nx, nfrac, nsrc, nt]
        ns  = size(bms, 3);
        bluff_frac = zeros(nx, nt);
        for it = 1:nt
            for j = 1:nx
                total = sum(sum(bms(j,:,:,it))) + 1e-12;
                bluff = 0;
                if ns >= 3; bluff = bluff + sum(bms(j,:,3,it)); end
                if ns >= 4; bluff = bluff + sum(bms(j,:,4,it)); end
                bluff_frac(j,it) = min(1, max(0, bluff/total));
            end
        end

    elseif ~isempty(ncfile) && exist(ncfile, 'file') == 2
        vnames = {ncinfo(ncfile).Variables.Name};
        if ismember('bed_mass_source', vnames)
            bms = double(ncread(ncfile, 'bed_mass_source'));  % [nx, nfrac, nsrc, nt]
            ns  = size(bms, 3);
            bluff_frac = zeros(nx, nt);
            for it = 1:nt
                for j = 1:nx
                    total = sum(sum(bms(j,:,:,it))) + 1e-12;
                    bluff = 0;
                    if ns >= 3; bluff = bluff + sum(bms(j,:,3,it)); end
                    if ns >= 4; bluff = bluff + sum(bms(j,:,4,it)); end
                    bluff_frac(j,it) = min(1, max(0, bluff/total));
                end
            end
        end
    end

    % ---- Build figure ---------------------------------------------------
    % Always: (a) profiles, (b) dzb.  Add (c) D50 and/or (d) provenance.
    if ~isempty(d50_surf) && ~isempty(bluff_frac)
        n_panels = 4;
    elseif ~isempty(d50_surf) || ~isempty(bluff_frac)
        n_panels = 3;
    else
        n_panels = 2;
    end

    fig_w = 400 + 300*max(2, n_panels);
    figure('Name', ttl, 'NumberTitle', 'off', 'Color', 'w', ...
           'Position', [30 60 fig_w 480]);

    pan = 0;

    % (a) Profile evolution
    pan = pan + 1;
    ax1 = subplot(1, n_panels, pan);
    hold on;
    for k = 1:n_snap
        it = snap_idx(k);
        yr = t_yr(it);
        lw = 1.5 + 0.5*(k == 1 | k == n_snap);
        ls = '-'; if k == 1; ls = '--'; end
        plot(x, zb(:,it), 'Color', snap_cmap(k,:), ...
             'LineWidth', lw, 'LineStyle', ls, ...
             'DisplayName', sprintf('t=%.1f yr', yr));
    end
    plot(x([1 end]), [0 0], 'b:', 'LineWidth', 0.8, 'HandleVisibility','off');
    % Mark bluff zone
    xbluff = [1800 1800 1860 1860];
    ybluff = [-25 12 12 -25];
    fill(xbluff, ybluff, [0.9 0.85 0.7], 'EdgeColor','none', ...
         'FaceAlpha', 0.25, 'HandleVisibility','off');
    xlabel('Cross-shore distance (m)'); ylabel('Elevation (m)');
    title('Profile evolution');
    legend('Location', 'northwest', 'FontSize', 7);
    ylim([-22 12]); xlim([0 2500]);
    grid on; box on;

    % (b) Net bed-level change
    pan = pan + 1;
    ax2 = subplot(1, n_panels, pan);
    dzb = zb(:,end) - z0;
    barh_colored(ax2, x, dzb);
    xlabel('Cross-shore distance (m)'); ylabel('\Deltaz_b (m)');
    title('Net bed-level change (final − initial)');
    xlim([0 2500]); grid on; box on;

    % (c) Surface D50 Hovmoller
    if ~isempty(d50_surf)
        pan = pan + 1;
        ax3 = subplot(1, n_panels, pan);
        log_d50 = log10(max(d50_surf, 0.01));   % log10(mm)
        imagesc(ax3, x, t_yr, log_d50');
        set(ax3, 'YDir', 'normal');
        axis(ax3, 'tight');
        colormap(ax3, flip(hot(128)));
        cb3 = colorbar(ax3);
        % Label colorbar with mm ticks
        tick_mm = [0.02, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0];
        tick_log = log10(tick_mm);
        clim_lo = log10(0.02); clim_hi = log10(2.0);
       clim(ax3, [clim_lo, clim_hi]);
        cb3.Ticks = tick_log(tick_log >= clim_lo & tick_log <= clim_hi);
        cb3.TickLabels = arrayfun(@(v) sprintf('%.2g', 10^v), cb3.Ticks, ...
                                  'UniformOutput', false);
        cb3.Label.String = 'Surface D_{50} (mm)';
        xlabel('Cross-shore distance (m)'); ylabel('Time (years)');
        title('Surface D_{50}');
        % Source region boundaries
        for xb = [1500, 1800, 1860]
            hold(ax3,'on');
            plot(ax3, [xb xb], [min(t_yr) max(t_yr)], 'w--', 'LineWidth',1.0);
        end
        box on;
    end

    % (d) Bluff-derived provenance fraction Hovmoller
    if ~isempty(bluff_frac)
        pan = pan + 1;
        ax4 = subplot(1, n_panels, pan);
        imagesc(ax4, x, t_yr, bluff_frac');
        set(ax4, 'YDir', 'normal');
        axis(ax4, 'tight');
        colormap(ax4, [linspace(1,0.98,64)', linspace(1,0.65,64)', linspace(1,0.10,64)'; ...
                       linspace(0.98,0.72,64)', linspace(0.65,0.10,64)', linspace(0.10,0.10,64)']);
        clim(ax4, [0 1]);
        cb4 = colorbar(ax4);
        cb4.Label.String = 'Bluff+tundra fraction';
        xlabel('Cross-shore distance (m)'); ylabel('Time (years)');
        title('Bluff+tundra provenance');
        colormap jet
        for xb = [1500, 1800, 1860]
            hold(ax4,'on');
            plot(ax4, [xb xb], [min(t_yr) max(t_yr)], 'k--', 'LineWidth',1.0);
        end
        box on;
    end

    if isfield(r, 'has_real_data') && r.has_real_data
        src = 'real TUK forcing';
    else
        src = 'synthetic forcing';
    end
    sgtitle(sprintf('%s  [%s]', ttl, src), 'FontSize', 11, 'FontWeight', 'bold');
end

% =========================================================================
%  MISC HELPERS
% =========================================================================

function opts = defaultopts()
    opts.juliaexe        = 'julia';
    opts.juliaproject    = '';
    opts.exe             = '';
    opts.outdir          = fullfile(tempdir, 'cshorejlruns');
    opts.casesdir        = '';   % override for benchmark cases dir
    opts.kugluktuk_dir   = '';   % path to Kugluktuk data dir (thermal/bluff demos)
    opts.tuktoyaktuk_dir = '';   % path to Tuktoyaktuk data dir (longterm demo)
    opts.nrclab_dir      = '';   % path to NRC Lab data dir (revetment demo)
    opts.plot            = true;
    opts.verbose         = true;
end

function opts = mergeopts(base, over)
    opts = base;
    fields = fieldnames(over);
    for i = 1:length(fields)
        opts.(fields{i}) = over.(fields{i});
    end
end

function d = ensuredir(varargin)
    for i = 1:nargin
        d = varargin{i};
        if ~isempty(d) && ~exist(d, 'dir')
            mkdir(d);
        end
    end
    if nargin > 0; d = varargin{1}; end
end

function root = reporoot()
% Returns the CSHORE.jl repo root (parent of the matlab/ directory).
    root = fileparts(fileparts(mfilename('fullpath')));
end

function n = infilefirstint(line)
    toks = strsplit(strtrim(line));
    n = str2double(toks{1});
end

function writecsv(path, headers, data)
    fid = fopen(path, 'w');
    fprintf(fid, '%s\n', strjoin(headers, ','));
    for i = 1:size(data, 1)
        row = arrayfun(@(x) sprintf('%.8g', x), data(i,:), 'UniformOutput', false);
        fprintf(fid, '%s\n', strjoin(row, ','));
    end
    fclose(fid);
end

function mat = readrefblock(path, ncols)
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

function x = ftobx(refob)
    x = refob(:, 1);
end
