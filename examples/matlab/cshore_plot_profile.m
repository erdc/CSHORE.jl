function fig = cshore_plot_profile(res, varargin)
%CSHORE_PLOT_PROFILE  Initial and final profile, with the bed change below.
%   fig = cshore_plot_profile(res, 'name', value, ...)
%   res      from cshore_read_results
%   'title'  text above the figure
%   'zoom'   true (default) = show the part of the profile that changed; false = all
%   'xlim', 'ylim'   limits of the profile panel, e.g. [270 330]; they override 'zoom'
opt = cshore_parse_options(struct('title', '', 'zoom', true, 'xlim', [], 'ylim', []), varargin, 'cshore_plot_profile');
x = res.x;
z0 = res.zb(1, :);
z1 = res.zb(end, :);
fig = figure('Color', 'w', 'Position', [80 80 720 520]);
a1 = subplot(3, 1, [1 2]);
hold(a1, 'on');
plot(a1, x, z0, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.4, 'DisplayName', 'initial');
plot(a1, x, z1, '-', 'Color', [0.84 0.15 0.16], 'LineWidth', 1.6, 'DisplayName', 'final');
if isfield(res, 'frozen_table')
    plot(a1, x, res.frozen_table(end, :), ':', 'Color', [0.12 0.47 0.71], 'LineWidth', 1.0, ...
         'DisplayName', 'frozen ground (final)');
end
top = max(res.swl);
if isfinite(top)
    plot(a1, [x(1) x(end)], [top top], '--', 'Color', [0.12 0.47 0.71], 'LineWidth', 0.8, ...
         'DisplayName', sprintf('highest still water %.2f m', top));
end
if isfield(res, 'runup_z') && any(isfinite(res.runup_z))
    top = max(res.runup_z);
    plot(a1, [x(1) x(end)], [top top], ':', 'Color', [0.12 0.47 0.71], 'LineWidth', 0.8, ...
         'DisplayName', sprintf('highest swash limit %.2f m', top));
end
ylabel(a1, 'elevation (m)');
grid(a1, 'on');
box(a1, 'on');
legend(a1, 'show', 'Location', 'northwest');
if ~isempty(opt.title)
    title(a1, opt.title, 'Interpreter', 'none', 'FontSize', 10, 'FontWeight', 'normal');
end

a2 = subplot(3, 1, 3);
hold(a2, 'on');
dz = res.dz(end, :);
dz(~isfinite(dz)) = 0;
area(a2, x, min(dz, 0), 'FaceColor', [0.93 0.55 0.55], 'EdgeColor', 'none', 'DisplayName', 'erosion');
area(a2, x, max(dz, 0), 'FaceColor', [0.55 0.70 0.90], 'EdgeColor', 'none', 'DisplayName', 'deposition');
plot(a2, x, dz, 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');
ylabel(a2, 'bed change (m)');
xlabel(a2, 'cross-shore distance x (m), landward to the right');
grid(a2, 'on');
box(a2, 'on');
legend(a2, 'show', 'Location', 'best');

lim = [x(1) x(end)];
if opt.zoom
    [lo, hi] = cshore_focus(res);
    lim = [lo hi];
end
if ~isempty(opt.xlim)
    lim = opt.xlim;
end
set([a1 a2], 'XLim', lim);
if ~isempty(opt.ylim)
    set(a1, 'YLim', opt.ylim);
else
    in = x(:).' >= lim(1) & x(:).' <= lim(2);
    zz = [z0(in) z1(in)];
    set(a1, 'YLim', [min(zz) - 0.3, max(zz) + 0.5]);
end
end
