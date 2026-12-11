function path = cshore_write_case(c, folder)
%CSHORE_WRITE_CASE  Write a case struct into a folder; return the path of case.cshore.
%   path = cshore_write_case(c, folder)
%   Writes case.cshore (TOML), bathy.csv, waves.csv and one CSV per feature that carries a
%   series or a per-point column. The [options] flag of every feature block is set.
cshore_check_case(c);
if exist(folder, 'dir') ~= 7
    mkdir(folder);
end
has = @(name) isfield(c, name);

opts = c.options;
auto = {'iprofl', true, double(~isempty(c.sediment)); 'iangle', any(c.wangle ~= 0), 1; ...
        'ithermal', has('thermal'), 1; 'iaeolian', has('aeolian'), 1; 'igroundwater', has('groundwater'), 1; ...
        'iwindshear', has('windshear'), 1; 'iperm', has('porous'), 1; 'iasym', has('wave_nonlinearity'), 1; ...
        'iface_reflect', has('face_reflect'), 1; 'itide', has('tidal'), 1; 'icurrent', has('current'), 1; ...
        'iwind', has('wind'), 1; 'iveg', has('vegetation'), 1; ...
        'icreep', has('slopes') && isfield(c.slopes, 'creep'), 1; ...
        'isedav', ~isempty(c.hardbottom), 1};
for k = 1:size(auto, 1)
    if auto{k, 2} && ~isfield(opts, auto{k, 1})
        opts.(auto{k, 1}) = auto{k, 3};
    end
end
if has('vegetation') && isfield(c.vegetation, 'iveg') && ~isfield(c.options, 'iveg')
    opts.iveg = c.vegetation.iveg;
end

S = {'options', opts, 'The switchboard: a flag turns a process on, its own section says how. iprofl 1 = movable bed.'; ...
     'grid', c.grid, 'dx = grid spacing (m). Mode "extended" refines the beach face to 0.1 m unless dx_fine = 0.'};

bathy = struct('file', 'bathy.csv');
if numel(c.friction) == 1
    bathy.friction = c.friction;
    write_csv(fullfile(folder, 'bathy.csv'), {'x', 'z'}, [c.x c.z]);
else
    write_csv(fullfile(folder, 'bathy.csv'), {'x', 'z', 'friction'}, [c.x c.z c.friction]);
end
if ~isempty(c.hardbottom_z)
    bathy.hardbottom_z = c.hardbottom_z;
end
if ~isempty(c.hardbottom)
    hb = c.hardbottom;
    hb(~isfinite(hb)) = -1.0e4;
    fid = fopen(fullfile(folder, 'hardbottom.csv'), 'w');
    fprintf(fid, '%.6f\n', hb);
    fclose(fid);
    bathy.hardbottom_file = 'hardbottom.csv';
end
if has('bathymetry')
    f = fieldnames(c.bathymetry);
    for k = 1:numel(f)
        bathy.(f{k}) = c.bathymetry.(f{k});
    end
end
S(end + 1, :) = {'bathymetry', bathy, ['bathy.csv: x (m, increasing landward), z (m, positive up) [, friction]. ' ...
                 'hardbottom_z / hardbottom_file: the erosion bound.']};
if ~isempty(c.sediment)
    S(end + 1, :) = {'sediment', c.sediment, 'd50 in metres. Keys left out take cshore.f''s values.'};
end
if ~isempty(fieldnames(c.breaking))
    S(end + 1, :) = {'breaking', c.breaking, 'gamma = breaker ratio'};
end

waves = struct('time', c.time, 'hrms', c.hrms, 'tp', c.tp, 'swl', c.swl, 'wangle', c.wangle);
if ~isempty(c.wsetup)
    waves.wset = c.wsetup;
end
bnd = to_csv(folder, 'waves.csv', waves, {'time', 'hrms', 'tp', 'swl', 'wangle', 'wset'}, 'bc_file');
if ~isempty(c.t_end)
    bnd.t_end = c.t_end;
end
if has('wind')
    w = c.wind;
    if ~isfield(w, 'wangle')
        w.wangle = 0;
    end
    to_csv(folder, 'wind.csv', w, {'time', 'w10', 'wangle', 'windcd'}, 'wind_file');
    bnd.wind_file = 'wind.csv';
end
S(end + 1, :) = {'boundary', bnd, ['waves.csv: time (s), hrms (m), tp (s), swl (m), wangle (deg): the edges of the ' ...
                 'forcing windows. wind.csv: time, w10 (m/s), wangle (deg, blown TO, 0 = onshore) [, windcd].']};

if has('multifraction')
    mf = c.multifraction;
    ng = numel(mf.grain_sizes);
    if ~isfield(mf, 'initial_fractions')
        mf.initial_fractions = ones(1, ng) / ng;
    end
    if isfield(mf, 'fractions')
        write_csv(fullfile(folder, 'fractions.csv'), regexp(sprintf('f%d ', 1:ng), '\S+', 'match'), mf.fractions);
        mf = rmfield(mf, 'fractions');
        mf.fractions_file = 'fractions.csv';
    end
    S(end + 1, :) = {'multifraction', mf, 'Grain sizes (m) and their initial mass fractions.'};
end
if has('thermal')
    blk = to_csv(folder, 'climate.csv', c.thermal, {'time', 'T_air', 'T_water', 'snow_depth'}, 'thermal_bc_file');
    S(end + 1, :) = {'thermal', blk, ['Permafrost: a ground column of nz cells of dz (m) under every node. Only thawed ' ...
                     'ground erodes. climate.csv: time (s), T_air, T_water (deg C) [, snow_depth (m)].']};
end
if has('porous')
    blk = c.porous;
    if isfield(blk, 'x')
        blk = to_csv(folder, 'porous.csv', blk, {'x', 'z_bottom'}, 'porous_file');
    end
    S(end + 1, :) = {'porous', blk, 'A porous stone layer between the bed and z_bottom (cshore.f IPERM). porous.csv: x, z_bottom (m).'};
end
if has('vegetation')
    blk = c.vegetation;
    if isfield(blk, 'iveg')
        blk = rmfield(blk, 'iveg');
    end
    if isfield(blk, 'x')
        blk = to_csv(folder, 'veg.csv', blk, {'x', 'vegn', 'vegb', 'vegd', 'vegh'}, 'veg_file');
    end
    S(end + 1, :) = {'vegetation', blk, 'Vegetation drag (cshore.f IVEG): vegn stems/m2, vegb stem width (m), vegd stem height (m).'};
end
if has('tidal')
    S(end + 1, :) = {'tidal', to_csv(folder, 'tide.csv', c.tidal, {'time', 'detady', 'dswldt'}, 'file'), ...
                     'tide.csv: time (s), detady (alongshore water-surface slope) [, dswldt (m/s)] (cshore.f ITIDE).'};
end
if has('current')
    S(end + 1, :) = {'current', to_csv(folder, 'current.csv', c.current, {'time', 'vbc'}, 'file'), ...
                     'current.csv: time (s), vbc (m/s): an imposed alongshore current.'};
end
plain = {'wave_nonlinearity', 'aeolian', 'windshear', 'groundwater', 'face_reflect', 'overtopping', ...
         'limiters', 'hydrodynamics', 'transport', 'numerics', 'solver', 'slopes'};
for k = 1:numel(plain)
    if has(plain{k})
        S(end + 1, :) = {plain{k}, c.(plain{k}), ''}; %#ok<AGROW>
    end
end
if has('slopes') && isfield(c.slopes, 'creep')
    S(end + 1, :) = {'slopes.creep', c.slopes.creep, 'Slow downslope creep (hillslope diffusion).'};
end

L = {['# CSHORE case: ' c.title], ...
     '# Written by cshore_write_case.m. Paths are relative to this file. Units: m, s, degrees.', ...
     '# Run it:  cshore_run(''<this folder>'')', '', ...
     '# The mode: "cshore_f" reproduces the original cshore.f (only its own inputs are accepted);', ...
     '# "extended" is the Julia model with its extensions. This key must stay above the first [section].', ...
     ['mode = "' c.mode '"']};
if c.allow_unbounded
    L{end + 1} = 'allow_unbounded = true   # a movable bed with no erosion bound, as cshore.f runs';
end
for k = 1:size(S, 1)
    L{end + 1} = ''; %#ok<AGROW>
    if ~isempty(S{k, 3})
        L{end + 1} = ['# ' S{k, 3}]; %#ok<AGROW>
    end
    L{end + 1} = ['[' S{k, 1} ']']; %#ok<AGROW>
    f = fieldnames(S{k, 2});
    w = max(cellfun(@numel, [f; {''}]));
    for j = 1:numel(f)
        v = S{k, 2}.(f{j});
        if ~isstruct(v)
            L{end + 1} = [f{j} repmat(' ', 1, w - numel(f{j})) ' = ' toml(v, [S{k, 1} '.' f{j}])]; %#ok<AGROW>
        end
    end
end
path = fullfile(folder, 'case.cshore');
fid = fopen(path, 'w');
if fid < 0
    error('cshore:input', 'cannot write %s', path);
end
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function s = toml(v, what)
% one MATLAB value as TOML text
if ischar(v)
    s = ['"' strrep(strrep(v, '\', '\\'), '"', '\"') '"'];
elseif islogical(v) && numel(v) == 1
    s = 'false';
    if v
        s = 'true';
    end
elseif isnumeric(v) || islogical(v)
    s = strjoin(cshore_num2str(v), ', ');
    if numel(v) ~= 1
        s = ['[' s ']'];
    end
else
    error('cshore:input', '%s: cannot write a value of class %s to a .cshore file (use numbers, true/false or char text).', ...
          what, class(v));
end
end

function blk = to_csv(folder, file, blk, cols, key)
% Move the columns `cols` of blk into a CSV file named by blk.(key); one number = a constant column.
cols = cols(isfield(blk, cols));
n = numel(blk.(cols{1}));
M = zeros(n, numel(cols));
for j = 1:numel(cols)
    v = double(blk.(cols{j}));
    if numel(v) ~= 1 && numel(v) ~= n
        error('cshore:input', '%s: %s has %d values but %d are needed.', file, cols{j}, numel(v), n);
    end
    M(:, j) = v(:);
end
write_csv(fullfile(folder, file), cols, M);
blk = rmfield(blk, cols);
blk.(key) = file;
end

function write_csv(path, header, M)
fid = fopen(path, 'w');
if fid < 0
    error('cshore:input', 'cannot write %s', path);
end
fprintf(fid, '%s\n', strjoin(header, ','));
for i = 1:size(M, 1)
    fprintf(fid, '%s\n', strjoin(cshore_num2str(M(i, :)), ','));
end
fclose(fid);
end
