function cshore_check_case(c)
%CSHORE_CHECK_CASE  Check a case struct; stop with a message that says what to change.
%   cshore_check_case(c)   call it after changing a case struct by hand
%   Errors: 'cshore:input', 'cshore:refusal' (an extended-only setting in the default mode).
E = 'cshore:input';
nl = char(10);
[sections, flags, extflags] = cshore_sections();
if ~ischar(c.mode) || ~any(strcmp(c.mode, {'cshore_f', 'extended'}))
    error(E, 'mode must be ''cshore_f'' (default; reproduces cshore.f) or ''extended'' (the Julia extensions).');
end
x = c.x; z = c.z; t = c.time;

if numel(x) < 3 || numel(z) ~= numel(x) || any(~isfinite(x)) || any(~isfinite(z))
    error(E, 'x and z must have the same length (at least 3 points, got %d and %d) and hold no NaN or Inf.', numel(x), numel(z));
end
if any(diff(x) <= 0)
    error(E, 'x must increase strictly (cross-shore distance, offshore to onshore).');
end
if numel(t) < 2 || t(1) ~= 0 || any(diff(t) <= 0)
    error(E, 'time must start at 0 and increase (seconds; N times = N-1 forcing windows).');
end
if any(c.hrms < 0) || any(c.tp <= 0) || any(abs(c.wangle) >= 90)
    error(E, 'hrms must be >= 0, tp > 0 (use hrms = 0 for no waves) and wangle within -90..90 degrees.');
end
if any(c.swl - z(1) <= 0)
    error(E, ['The offshore end of the profile (z(1) = %g m) is above the water level (lowest swl = %g m). ' ...
              'x must increase LANDWARD and the first point must be under water: reverse the profile ' ...
              '(x = max(x) - flipud(x); z = flipud(z)) or check the datum.'], z(1), min(c.swl));
end
if ~(c.grid.dx > 0)
    error(E, 'dx: the grid spacing must be > 0 m.');
end

f = fieldnames(c.options);
for k = 1:numel(f)
    if ~any(strcmp(f{k}, flags))
        error(E, 'options has no flag ''%s''. Flags: %s.', f{k}, strjoin(flags, ', '));
    end
end
names = fieldnames(sections);
for k = 1:numel(names)
    if isfield(c, names{k}) && isstruct(c.(names{k})) && ~isempty(sections.(names{k}))
        f = fieldnames(c.(names{k}));
        bad = f(~ismember(f, sections.(names{k})));
        if ~isempty(bad)
            error(E, '[%s] has no setting ''%s''. Settings of [%s]: %s.', names{k}, bad{1}, names{k}, ...
                  strjoin(sections.(names{k}), ', '));
        end
    end
end

if isempty(c.friction)
    error(E, ['friction is required (the model does not guess it): 0.002 is cshore.f''s smooth-bed value, ' ...
              '0.015 a usual sandy-beach value, about 0.1 a gravel beach.']);
end
if any(c.friction <= 0) || any(c.friction > 1) || (numel(c.friction) > 1 && numel(c.friction) ~= numel(x))
    error(E, 'friction must be a friction factor between 0 and 1: one number, or one per profile point.');
end
sed = c.sediment;
movable = getf(c.options, 'iprofl', double(~isempty(sed))) ~= 0;
if movable && (~isfield(sed, 'd50') || ~(sed.d50 > 1e-6 && sed.d50 <= 0.1))
    error(E, 'A movable bed needs ''sediment'', struct(''d50'', ...): the median grain size in METRES (0.3 mm sand is 0.3e-3).');
end
hb = c.hardbottom;
if ~isempty(hb) && (numel(hb) ~= numel(x) || any(isfinite(hb) & hb > z + 1e-9))
    error(E, ['hardbottom needs one elevation per profile point, nowhere above the bed: it is the surface ' ...
              'the bed cannot erode below (-Inf = none at that point).']);
end
if movable && isempty(c.hardbottom_z) && isempty(hb) && ~isfield(c, 'thermal') && ~isfield(c, 'porous') && ~c.allow_unbounded
    error(E, ['A movable bed needs an erosion bound. Give one of:' nl ...
              '    ''hardbottom_z'', <level in m>   a level the bed never erodes below' nl ...
              '    ''hardbottom'', <array>          a structure or rock surface, one elevation per profile point' nl ...
              '    ''thermal'', struct(...)         frozen ground is the bound (mode ''extended'')' nl ...
              '    ''allow_unbounded'', true        no bound at all, as the original cshore.f runs']);
end

need = {'multifraction', {'grain_sizes'}; 'thermal', {'time', 'T_air', 'T_water'}; 'wind', {'time', 'w10'}; ...
        'tidal', {'time', 'detady'}; 'current', {'time', 'vbc'}; 'vegetation', {'vegn', 'vegb', 'vegd'}};
if isfield(c, 'vegetation') && ~isfield(c.vegetation, 'x')
    need{end, 2} = {'x_start', 'x_end', 'vegn', 'vegb', 'vegd'};
end
if isfield(c, 'porous') && isfield(c.porous, 'x')
    need(end + 1, :) = {'porous', {'x', 'z_bottom'}};
end
for k = 1:size(need, 1)
    if isfield(c, need{k, 1}) && ~all(isfield(c.(need{k, 1}), need{k, 2}))
        error(E, '''%s'' needs: %s.', need{k, 1}, strjoin(need{k, 2}, ', '));
    end
end
if isfield(c, 'multifraction')
    mf = c.multifraction;
    ng = numel(mf.grain_sizes);
    fr = getf(mf, 'initial_fractions', ones(1, ng) / ng);
    if any(mf.grain_sizes <= 1e-6) || any(mf.grain_sizes > 0.5) || numel(fr) ~= ng || abs(sum(fr) - 1) > 1e-6 || any(fr < 0)
        error(E, 'multifraction: grain_sizes are in METRES (0.2 mm = 0.2e-3); initial_fractions: one per size, summing to 1.');
    end
    if isfield(mf, 'fractions') && ~isequal(size(mf.fractions), [numel(x), ng])
        error(E, 'multifraction fractions must have size (profile points, grain sizes) = (%d, %d).', numel(x), ng);
    end
end
if isfield(c, 'thermal') && (c.thermal.time(1) > t(1) || c.thermal.time(end) < t(end))
    error(E, 'thermal time must cover the run (%g..%g s).', t(1), t(end));
end
if (isfield(c, 'aeolian') && ~isfield(c, 'wind')) || (isfield(c, 'windshear') && ~isfield(c, 'aeolian'))
    error(E, 'aeolian transport needs ''wind'', struct(''time'', ..., ''w10'', ...); windshear needs ''aeolian''.');
end

if strcmp(c.mode, 'extended')
    return
end
bad = {};
for k = 1:numel(extflags)
    if getf(c.options, extflags{k}, 0) ~= 0
        bad{end + 1} = sprintf('options %s = %g', extflags{k}, c.options.(extflags{k})); %#ok<AGROW>
    end
end
ext = {'thermal', 'the permafrost thermal model'; 'aeolian', 'wind-blown (aeolian) sand transport'; ...
       'groundwater', 'the beach water-table and surface-moisture model'; ...
       'windshear', 'topographic wind shear for the aeolian transport'; ...
       'wave_nonlinearity', 'wave skewness / asymmetry in the bedload'; ...
       'face_reflect', 'wave reflection at a steep face'; 'current', 'an imposed alongshore current'};
for k = 1:size(ext, 1)
    if isfield(c, ext{k, 1})
        bad{end + 1} = sprintf('%s (%s)', ext{k, 1}, ext{k, 2}); %#ok<AGROW>
    end
end
if isfield(c, 'multifraction') && numel(c.multifraction.grain_sizes) > 1
    bad{end + 1} = sprintf('multifraction grain_sizes (%d grain sizes; cshore.f transports one)', ...
                           numel(c.multifraction.grain_sizes));
end
rules = {'grid', 'dx_fine', 0, 'a fine grid band; cshore.f has a uniform grid'; ...
         'grid', 'refine_x0', [], 'a fine grid band'; 'grid', 'refine_x1', [], 'a fine grid band'; ...
         'grid', 'refine_z0', [], 'a fine grid band'; 'grid', 'refine_z1', [], 'a fine grid band'; ...
         'multifraction', 'transport_formula', 'original', 'cshore.f: "original"'; ...
         'multifraction', 'use_hiding_exposure', false, 'cshore.f: false'; ...
         'multifraction', 'use_size_dependent_shields', false, 'cshore.f: one constant Shields number'; ...
         'multifraction', 'n_face_flux_smooth', 0, 'cshore.f: 0'; ...
         'slopes', 'tanphi_dry', 0, 'dry slope failure; cshore.f has none'; ...
         'slopes', 'wet_face_repose', false, 'slope failure; cshore.f has none'; ...
         'slopes', 'underwater', false, 'avalanching; cshore.f has none'; ...
         'slopes', 'creep', [], 'hillslope creep'; ...
         'breaking', 'method', 'constant', 'cshore.f: a constant breaker ratio gamma'; ...
         'breaking', 'delay', 0, 'cshore.f: 0'; 'sediment', 'washload_d', 0, 'cshore.f: 0'; ...
         'vegetation', 'root_binding', false, 'cshore.f: false'; ...
         'bathymetry', 'friction_model', 'constant', 'cshore.f: a constant friction factor'};
for k = 1:size(rules, 1)
    blk = getf(c, rules{k, 1}, []);
    if isfield(blk, rules{k, 2}) && ~isequal(blk.(rules{k, 2}), rules{k, 3})
        bad{end + 1} = sprintf('%s %s (%s)', rules{k, 1}, rules{k, 2}, rules{k, 4}); %#ok<AGROW>
    end
end
if ~isempty(c.wsetup) && any(c.wsetup(:) ~= 0) && getf(c.options, 'ilab', 0) ~= 1
    bad{end + 1} = 'wsetup (an imposed setup; cshore.f computes it in a field run)';
end
if isfield(c, 'wind') && isfield(c.wind, 'windcd')
    bad{end + 1} = 'wind windcd (cshore.f computes the drag coefficient)';
end
if ~isempty(bad)
    error('cshore:refusal', '%s', ['The default mode (''mode'', ''cshore_f'') reproduces cshore.f, which does ' ...
          'not have:' nl '    ' strjoin(bad, [nl '    ']) nl 'To use these, pass ''mode'', ''extended'' (the ' ...
          'Julia extensions with their own defaults); to stay with cshore.f, remove them.']);
end
end

function v = getf(s, name, default)
v = default;
if isstruct(s) && isfield(s, name)
    v = s.(name);
end
end
