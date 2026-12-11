function fig = cshore_plot_bed_change(res, varargin)
%CSHORE_PLOT_BED_CHANGE  Space-time panel of the bed change (x across, time up).
%   fig = cshore_plot_bed_change(res, 'title', '...', 'zoom', true)
%   Red is erosion, blue is deposition. The black line is the swash limit.
opt = cshore_parse_options(struct('title', '', 'zoom', true), varargin, 'cshore_plot_bed_change');
x = res.x(:).';
tt = res.time(:) / 3600;
unit = 'hours';
if tt(end) > 96
    tt = tt / 24;
    unit = 'days';
end
dz = res.dz;
a = sort(abs(dz(isfinite(dz))));
vmax = max(a(max(1, ceil(0.995 * numel(a)))), 0.01);
fig = figure('Color', 'w', 'Position', [80 80 720 340]);
pcolor(x, tt, dz);
shading flat
m = linspace(0, 1, 32).';
colormap(gca, [ones(32, 1) m m; flipud(m) flipud(m) ones(32, 1)]);
caxis([-vmax vmax]);
cb = colorbar;
ylabel(cb, 'bed change (m): red erosion, blue deposition');
hold on
if isfield(res, 'runup_x') && any(isfinite(res.runup_x))
    plot(res.runup_x, tt, 'k-', 'LineWidth', 0.8);
end
xlabel('cross-shore distance x (m)');
ylabel(['time (' unit ')']);
if opt.zoom
    [lo, hi] = cshore_focus(res);
    xlim([lo hi]);
end
if ~isempty(opt.title)
    title(opt.title, 'Interpreter', 'none', 'FontSize', 10, 'FontWeight', 'normal');
end
set(gca, 'Layer', 'top');
box on
end
