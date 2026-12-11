function s = cshore_summary(res, z_ref)
%CSHORE_SUMMARY  Key numbers of a run, from cshore_read_results output.
%   s = cshore_summary(res)
%   s = cshore_summary(res, z_ref)
%   Fields: nodes, ntime, hours, max_erosion / max_accretion (m) and where
%   (x_max_erosion, x_max_accretion), eroded_volume and deposited_volume (m3 per m
%   of shore), max_runup_z (m), finite (the bed holds no NaN), and contour_retreat:
%   the retreat of the contour z_ref (default: the final still-water level, i.e.
%   the shoreline; positive = landward).
x = res.x(:).';
dz = res.dz(end, :);
dxc = gradient(x);
ok = isfinite(dz);
s = struct();
s.nodes = numel(x);
s.ntime = numel(res.time);
s.hours = res.time(end) / 3600;
[lo, i] = min(dz);
[hi, j] = max(dz);
s.max_erosion = -lo;
s.x_max_erosion = x(i);
s.max_accretion = hi;
s.x_max_accretion = x(j);
s.eroded_volume = -sum(min(dz(ok), 0) .* dxc(ok));
s.deposited_volume = sum(max(dz(ok), 0) .* dxc(ok));
s.max_runup_z = NaN;
if isfield(res, 'runup_z')
    s.max_runup_z = max(res.runup_z);
end
s.finite = all(isfinite(res.zb(:)));
if nargin < 2 || isempty(z_ref)
    w = res.swl(isfinite(res.swl));
    z_ref = 0;
    if ~isempty(w)
        z_ref = w(end);
    end
end
s.z_ref = z_ref;
s.contour_retreat = contour_x(x, res.zb(end, :), z_ref) - contour_x(x, res.zb(1, :), z_ref);
end

function xc = contour_x(x, z, level)
% position of the most seaward up-crossing of `level` (NaN if there is none)
above = z >= level;
i = find(~above(1:end - 1) & above(2:end), 1);
xc = NaN;
if ~isempty(i)
    xc = x(i) + (level - z(i)) * (x(i + 1) - x(i)) / (z(i + 1) - z(i));
end
end
