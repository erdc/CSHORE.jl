function fig = cshore_plot_compare(results, labels, varargin)
%CSHORE_PLOT_COMPARE  Final profiles and bed change of several runs on one figure.
%   fig = cshore_plot_compare(results, labels, 'name', value, ...)
%   results  cell array of cshore_read_results structs (they may be on different grids)
%   labels   cell array of text, one per run
%   'title'  text above the figure
%   'zoom'   true (default) = show the part of the profile that changed
%   'xlim', 'ylim'   limits of the profile panel; they override 'zoom'
opt = cshore_parse_options(struct('title', '', 'zoom', true, 'xlim', [], 'ylim', []), varargin, 'cshore_plot_compare');
colors = [0.12 0.47 0.71; 1.00 0.50 0.05; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.40 0.74; 0.55 0.34 0.29];
fig = figure('Color', 'w', 'Position', [80 80 720 520]);
a1 = subplot(3, 1, [1 2]);
hold(a1, 'on');
a2 = subplot(3, 1, 3);
hold(a2, 'on');
r0 = results{1};
plot(a1, r0.x, r0.zb(1, :), '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.4, 'DisplayName', 'initial');
lim = [Inf -Inf];
for n = 1:numel(results)
    r = results{n};
    col = colors(mod(n - 1, size(colors, 1)) + 1, :);
    plot(a1, r.x, r.zb(end, :), '-', 'Color', col, 'LineWidth', 1.5, 'DisplayName', labels{n});
    plot(a2, r.x, r.dz(end, :), '-', 'Color', col, 'LineWidth', 1.3);
    [lo, hi] = cshore_focus(r);
    lim = [min(lim(1), lo), max(lim(2), hi)];
end
plot(a2, [r0.x(1) r0.x(end)], [0 0], 'k-', 'LineWidth', 0.5);
ylabel(a1, 'elevation (m)');
ylabel(a2, 'bed change (m)');
xlabel(a2, 'cross-shore distance x (m), landward to the right');
grid(a1, 'on'); box(a1, 'on');
grid(a2, 'on'); box(a2, 'on');
lg = legend(a1, 'show', 'Location', 'northwest');
set(lg, 'Interpreter', 'none');
if ~isempty(opt.title)
    title(a1, opt.title, 'Interpreter', 'none', 'FontSize', 10, 'FontWeight', 'normal');
end
if ~opt.zoom
    lim = [r0.x(1) r0.x(end)];
end
if ~isempty(opt.xlim)
    lim = opt.xlim;
end
set([a1 a2], 'XLim', lim);
if ~isempty(opt.ylim)
    set(a1, 'YLim', opt.ylim);
else
    in = r0.x(:).' >= lim(1) & r0.x(:).' <= lim(2);
    zz = r0.zb(1, in);
    for n = 1:numel(results)
        r = results{n};
        in = r.x(:).' >= lim(1) & r.x(:).' <= lim(2);
        zz = [zz r.zb(end, in)]; %#ok<AGROW>
    end
    set(a1, 'YLim', [min(zz) - 0.3, max(zz) + 0.5]);
end
end
