function c = cshore_new_case(x, z, time, hrms, tp, varargin)
%CSHORE_NEW_CASE  Describe one CSHORE run as a struct. Nothing is written yet.
%   c = cshore_new_case(x, z, time, hrms, tp, 'name', value, ...)
%   x, z        initial profile (m). x increases LANDWARD, z is positive up; the first point is
%               the offshore boundary and must be under water.
%   time        edges of the forcing windows (s), starting at 0. N times = N-1 windows.
%   hrms, tp    root-mean-square wave height (m, = Hs / 1.41) and peak period (s) at the
%               offshore boundary: one value per time, or one number.
%   'friction'  required. Bed friction factor: one number, or one per profile point (0.002
%               cshore.f's smooth bed, 0.015 a sandy beach, about 0.1 a gravel beach).
%   'swl'       still-water level, tide + surge (m): per time or one number (0).
%   'wangle'    wave angle from shore-normal (degrees).
%   'mode'      'cshore_f' (default: reproduces cshore.f) or 'extended'.
%   'dx'        grid spacing (m), default 1.
%   'sediment'  struct with at least d50 (m); makes the bed movable. Left out = a fixed bed.
%   'hardbottom_z'  the erosion bound: a level (m) the bed never erodes below.
%   'hardbottom'    or one elevation per profile point (-Inf = none).
%   'allow_unbounded'  true = a movable bed with no erosion bound, as cshore.f runs.
%   'options'   struct of [options] flags: struct('iroll', 1, 'iover', 1). The flags of the
%               feature blocks are set for you.
%   'breaking'  struct('gamma', 0.78).     'wsetup'  imposed setup at the boundary.
%   't_end'     end of the last window, laboratory input (options ilab = 1) only.
%   'title'     a line of text for the top of the input file.
%   Feature blocks ('name', struct). (E) = needs 'mode', 'extended'.
%     'grid'           struct('dx_fine', 0.1, 'refine_z0', 0, 'refine_z1', 5)        (E)
%     'slopes'         struct('tanphi_dry', 1.0)                                     (E)
%     'multifraction'  struct('grain_sizes', [..], 'initial_fractions', [..], ...)   (E)
%     'wave_nonlinearity'  struct('skewness', 1.0, 'asymmetry', 0.0)                 (E)
%     'thermal'        struct('time', t, 'T_air', Ta, 'T_water', Tw, 'T_init', -5)   (E)
%     'wind'           struct('time', t, 'w10', w, 'wangle', 0, 'windcd', 0)
%     'aeolian'        struct('z_contour', 2.5)                 (E), needs 'wind'
%     'groundwater'    struct('K', 5e-4, 'ne', 0.3, 'D', 5)                          (E)
%     'porous'         struct('x', x, 'z_bottom', zb, 'porosity', 0.4, 'stone_diameter', 0.05)
%     'vegetation'     struct('iveg', 1, 'x', xv, 'vegn', n, 'vegb', b, 'vegd', d)
%     'tidal', 'current' (E), 'face_reflect' (E), 'overtopping', 'limiters',
%     'numerics', 'solver', 'transport', 'hydrodynamics', 'windshear' (E).
%   Text values are char ('size_adaptive'), never cell arrays.
%   Errors: 'cshore:refusal' (an extended-only setting in the default mode), 'cshore:input'.
if nargin < 5
    error('cshore:input', 'cshore_new_case needs x, z, time, hrms and tp.');
end
if mod(numel(varargin), 2) ~= 0
    error('cshore:input', 'cshore_new_case: options come in ''name'', value pairs.');
end
n = numel(time);
c = struct();
c.title = '';
c.mode = 'cshore_f';
c.allow_unbounded = false;
c.x = double(x(:));
c.z = double(z(:));
c.time = double(time(:));
c.hrms = expand(hrms, n, 'hrms');
c.tp = expand(tp, n, 'tp');
c.swl = zeros(n, 1);
c.wangle = zeros(n, 1);
c.wsetup = [];
c.t_end = [];
c.friction = [];
c.hardbottom_z = [];
c.hardbottom = [];
c.options = struct();
c.grid = struct('dx', 1);
c.sediment = [];
c.breaking = struct();
sections = cshore_sections();
for k = 1:2:numel(varargin)
    name = varargin{k};
    val = varargin{k + 1};
    if ~ischar(name)
        error('cshore:input', 'cshore_new_case: option %d is not a name (text).', (k + 1) / 2);
    end
    switch name
        case {'swl', 'wangle', 'wsetup'}
            c.(name) = expand(val, n, name);
        case 'dx'
            c.grid.dx = val;
        case 'grid'
            f = fieldnames(val);
            for j = 1:numel(f)
                c.grid.(f{j}) = val.(f{j});
            end
        case {'title', 'mode', 'allow_unbounded', 't_end', 'hardbottom_z', 'options', 'sediment', 'breaking'}
            c.(name) = val;
        case {'friction', 'hardbottom'}
            c.(name) = double(val(:));
        otherwise
            if ~isfield(sections, name)
                error('cshore:input', ['cshore_new_case: unknown option or feature block ''%s''. Options: swl, ' ...
                      'wangle, mode, dx, friction, sediment, hardbottom_z, hardbottom, allow_unbounded, ' ...
                      'options, breaking, wsetup, t_end, title. Blocks: %s.'], name, ...
                      strjoin(fieldnames(sections).', ', '));
            end
            if ~isempty(val)
                if ~isstruct(val) || numel(val) ~= 1
                    error('cshore:input', ['cshore_new_case: ''%s'' must be one struct of settings ' ...
                          '(text values as char, not cell arrays).'], name);
                end
                c.(name) = val;
            end
    end
end
cshore_check_case(c);
end

function v = expand(v, n, name)
% a column of n values; one number means "constant"
v = double(v(:));
if numel(v) == 1
    v = repmat(v, n, 1);
end
if numel(v) ~= n
    error('cshore:input', '%s has %d values but %d are needed (one per time).', name, numel(v), n);
end
end
