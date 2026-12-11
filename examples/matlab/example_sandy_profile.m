function [x, z] = example_sandy_profile(varargin)
%EXAMPLE_SANDY_PROFILE  A sandy beach: concave shoreface, planar foreshore, berm, dune.
%   [x, z] = example_sandy_profile('name', value, ...)
%   Returns columns x (m, increasing landward, 0 = offshore boundary) and z (m, up).
%   Options (defaults): 'depth_offshore' 9, 'dune_crest' 6, 'berm' 1.6, 'length' 420,
%   'spacing' 2, 'foreshore_slope' 1/12, 'dune_slope' 1/2.5, 'berm_width' 18,
%   'crest_width' 14.
p = struct('depth_offshore', 9, 'dune_crest', 6, 'berm', 1.6, 'length', 420, 'spacing', 2, ...
           'foreshore_slope', 1 / 12, 'dune_slope', 1 / 2.5, 'berm_width', 18, 'crest_width', 14);
p = cshore_parse_options(p, varargin, 'example_sandy_profile');
x_crest = p.length - p.crest_width;
x_toe = x_crest - (p.dune_crest - p.berm) / p.dune_slope;
x_berm = x_toe - p.berm_width;
x_shore = x_berm - p.berm / p.foreshore_slope;
x_low = x_shore - 1 / p.foreshore_slope;
x = (0:p.spacing:p.length).';
a = (p.depth_offshore - 1) / x_low ^ (2 / 3);
z = zeros(size(x));
k = x < x_low;
z(k) = -1 - a * abs(x_low - x(k)) .^ (2 / 3);
k = x >= x_low & x < x_berm;
z(k) = (x(k) - x_shore) * p.foreshore_slope;
k = x >= x_berm & x < x_toe;
z(k) = p.berm + 0.2 * (x(k) - x_berm) / p.berm_width;
k = x >= x_toe & x < x_crest;
z(k) = p.berm + 0.2 + (x(k) - x_toe) * (p.dune_crest - p.berm - 0.2) / (x_crest - x_toe);
z(x >= x_crest) = p.dune_crest;
zs = conv([z(1); z(1); z; z(end); z(end)], ones(5, 1) / 5, 'valid');
zs(1) = z(1);
z = zs;
end
