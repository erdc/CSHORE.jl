function r = cshore_read_results(target)
%CSHORE_READ_RESULTS  Read a run's NetCDF output into a struct of plain arrays.
%   r = cshore_read_results(target)
%   target   a case folder, an output .nc file, or the struct returned by cshore_run.
%   Arrays over space and time have size (ntime, nx): row 1 is the start of the
%   run, row end the end. Dry nodes hold NaN in the wave fields.
%   Always present
%     x          (nx, 1)      cross-shore position (m); finer than the input at the beach face in mode 'extended'
%     time       (ntime, 1)   model time (s); hours = time / 3600
%     zb         (ntime, nx)  bed elevation (m)
%     dz         (ntime, nx)  bed change since the start (m; negative = erosion)
%     hrms       (ntime, nx)  root-mean-square wave height (m)
%     depth      (ntime, nx)  mean water depth (m)
%     setup      (ntime, nx)  wave setup above the still-water level (m)
%     eta        (ntime, nx)  mean water surface, zb + depth (m)
%     swl        (ntime, 1)   still-water level the model used (m)
%     umean      (ntime, nx)  mean cross-shore current, the undertow (m/s)
%     vmean      (ntime, nx)  mean alongshore current (m/s)
%     runup_z, runup_x (ntime, 1)  elevation and position of the landward swash limit
%     R2         (ntime, 1)   2 % run-up height above the still-water level (m)
%     twl_R2     (ntime, 1)   total water level of the 2 % run-up, swl + R2 (m)
%     overtopping (ntime, 1)  overtopping rate at the crest (m2/s)
%   With several grain sizes
%     grain_sizes (nf, 1), fractions (ntime, nx, nf) of the surface layer,
%     d50_surface (ntime, nx) mean grain size of the surface layer (m)
%   With the thermal model
%     thaw_depth, frozen_table, T_surface   (ntime, nx)
%   With the groundwater model
%     water_table (m), moisture (-)         (ntime, nx)
%   Also
%     info   the struct saved by cshore_run (mode, wall time, sediment budget)
%     file   the path read
if isstruct(target)
    if isfield(target, 'outfile') && ~isempty(target.outfile)
        target = target.outfile;
    else
        target = target.folder;
    end
end
file = target;
if exist(target, 'dir') == 7
    file = fullfile(target, 'output.nc');
end
if exist(file, 'file') ~= 2
    error('cshore:run', 'No output file %s. Run the case first: cshore_run(...).', file);
end
info = ncinfo(file);
names = {info.Variables.Name};
if ~all(ismember({'x', 'time', 'zb', 'h', 'hrms', 'wsetup'}, names))
    error('cshore:run', '%s is not a CSHORE output file.', file);
end
r = struct();
r.file = file;
r.x = series(file, 'x');
r.time = series(file, 'time');
nt = numel(r.time);
nx = numel(r.x);
if nt < 1
    error('cshore:run', '%s holds no time steps: the run did not finish. See run.log beside it.', file);
end
r.zb = field(file, info, 'zb');
r.dz = r.zb - repmat(r.zb(1, :), nt, 1);
depth = field(file, info, 'h');
setup = field(file, info, 'wsetup');
wet = depth > 1e-6;
r.depth = dry_nan(depth, wet);
r.hrms = dry_nan(field(file, info, 'hrms'), wet);
r.setup = dry_nan(setup, wet);
r.eta = dry_nan(r.zb + depth, wet);
r.swl = r.zb(:, 1) + depth(:, 1) - setup(:, 1);
if ~wet(1, 1)
    r.swl(1) = NaN;
end
pairs = {'umean', 'umean'; 'vmean', 'vmean'};
for k = 1:size(pairs, 1)
    if any(strcmp(pairs{k, 2}, names))
        r.(pairs{k, 1}) = dry_nan(field(file, info, pairs{k, 2}), wet);
    end
end
pairs = {'runup_z', 'runup_z'; 'runup_x', 'runup_x'; 'R2', 'runup_R2p'; 'twl_R2', 'twl_R2p'; ...
         'overtopping', 'overtopping_flux'};
for k = 1:size(pairs, 1)
    if any(strcmp(pairs{k, 2}, names))
        r.(pairs{k, 1}) = series(file, pairs{k, 2});
    end
end
if isfield(r, 'R2'), r.R2(1) = NaN; end
if isfield(r, 'twl_R2'), r.twl_R2(1) = NaN; end

if any(strcmp('bed_mass', names)) && any(strcmp('fraction', names))
    r.grain_sizes = series(file, 'fraction');
    nf = numel(r.grain_sizes);
    bm = double(ncread(file, 'bed_mass'));
    dims = {info.Variables(strcmp('bed_mass', names)).Dimensions.Name};
    [found, order] = ismember({'time', 'x', 'layer', 'fraction'}, dims);
    if all(found)
        bm = permute(bm, order);
    end
    top = reshape(bm(:, :, 1, :), nt, nx, nf);
    top(top < 0) = 0;
    tot = repmat(sum(top, 3), [1 1 nf]);
    r.fractions = top ./ tot;
    r.fractions(tot <= 0) = NaN;
    if any(strcmp('d50_surface', names))
        r.d50_surface = field(file, info, 'd50_surface');
    end
end
if any(strcmp('ALT', names))
    r.thaw_depth = field(file, info, 'ALT');
    r.frozen_table = field(file, info, 'zb_hard');
    r.T_surface = field(file, info, 'T_surface');
end
if any(strcmp('gw_eta', names))
    g = field(file, info, 'gw_eta');
    if any(abs(g(:)) > 0)
        r.water_table = g;
        r.moisture = field(file, info, 'theta');
    end
end
[p, s] = fileparts(file);
json = fullfile(p, [s '_run.json']);
if exist(json, 'file') == 2
    try
        r.info = jsondecode(fileread(json));
    catch
    end
end
end

function a = field(file, info, name)
% a (ntime, nx) array: ncread returns (x, time), so it is transposed
k = find(strcmp({info.Variables.Name}, name), 1);
a = double(ncread(file, name));
dims = {info.Variables(k).Dimensions.Name};
if numel(dims) == 2 && strcmp(dims{1}, 'x')
    a = a.';
end
a(abs(a) > 1e30) = NaN;
end

function a = series(file, name)
a = double(ncread(file, name));
a = a(:);
a(abs(a) > 1e30) = NaN;
end

function a = dry_nan(a, wet)
a(~wet) = NaN;
end
