%% 00 Setup
HERE = fileparts(which('cshore_new_case'));
if isempty(HERE)
    error('Make examples/matlab the current folder (cd), or add it to the MATLAB path, then run this again.');
end
CASES = fullfile(HERE, 'cases');
FIGS = fullfile(HERE, 'figures');
if exist(CASES, 'dir') ~= 7, mkdir(CASES); end
if exist(FIGS, 'dir') ~= 7, mkdir(FIGS); end
VERBOSE = isempty(getenv('CSHORE_EXAMPLES_QUIET'));
if ~exist('RESULTS', 'var')
    RESULTS = struct();
end
HOUR = 3600;
DAY = 86400;
BLUE = [0.12 0.47 0.71]; ORANGE = [1.00 0.50 0.05]; GREEN = [0.17 0.63 0.17]; RED = [0.84 0.15 0.16];
GREY = [0.35 0.35 0.35];

SETUP = cshore_setup();


%% 01 Sand beach and dune in a storm
[x, z] = example_sandy_profile();
[t, hrms, tp, swl] = example_storm('hours', 18);

case01 = cshore_new_case(x, z, t, hrms, tp, 'swl', swl, ...
    'friction', 0.015, ...
    'sediment', struct('d50', 0.3e-3), ...
    'hardbottom_z', -15, ...
    'dx', 1, ...
    'title', '01 sand beach and dune in a storm, default mode (cshore.f)');
folder = fullfile(CASES, '01_default_storm');
cshore_write_case(case01, folder);
run01 = cshore_run(folder, 'verbose', VERBOSE);
res01 = cshore_read_results(folder);

fig = cshore_plot_profile(res01, 'title', '01 Default mode (cshore.f): sand beach and dune, 18 h storm');
figfile = cshore_savefig(fig, fullfile(FIGS, '01_default_storm.png'));
cshore_savefig(cshore_plot_bed_change(res01, 'title', '01 bed change in space and time'), ...
               fullfile(FIGS, '01_default_storm_bed_change.png'));
RESULTS.ex01 = example_report('01', 'sand beach + dune, storm', 'cshore_f', run01, res01, figfile);


%% 02 Roller, oblique waves, tide, vegetation
[x, z] = example_sandy_profile();
t = (0:1:24).' * HOUR;
tide = 0.2 + 0.8 * sin(2 * pi * t / (12.42 * HOUR));
common = {'swl', tide, 'wangle', 20, ...
          'friction', 0.015, 'sediment', struct('d50', 0.3e-3), 'hardbottom_z', -15, 'dx', 1, ...
          'options', struct('iroll', 1)};
meadow = struct('iveg', 1, 'x', [170 200 270 300], ...
                'vegn', [0 150 150 0], ...
                'vegb', 0.008, ...
                'vegd', 0.4, ...
                'vegcd', 1.0, ...
                'uproot', false);
case02a = cshore_new_case(x, z, t, 1.3, 8.0, common{:}, 'title', '02 roller + oblique waves + tide');
case02b = cshore_new_case(x, z, t, 1.3, 8.0, common{:}, 'vegetation', meadow, ...
                          'title', '02 roller + oblique waves + tide + vegetation');
folders = {fullfile(CASES, '02_options_bare'), fullfile(CASES, '02_options_vegetation')};
cshore_write_case(case02a, folders{1});
cshore_write_case(case02b, folders{2});
cshore_run(folders{1}, 'verbose', VERBOSE);
run02 = cshore_run(folders{2}, 'verbose', VERBOSE);
bare = cshore_read_results(folders{1});
veg = cshore_read_results(folders{2});

[~, it] = max(bare.swl);
fig = figure('Color', 'w', 'Position', [80 80 720 780]);
both = {bare, veg};
labels = {'bare bed', 'with vegetation'};
colors = {BLUE, GREEN};
ylabels = {'Hrms (m)', 'wave setup (m)', 'alongshore current (m/s)', 'bed change after 24 h (m)'};
for p = 1:4
    ax = subplot(4, 1, p);
    hold(ax, 'on');
    for k = 1:2
        r = both{k};
        rows = {r.hrms(it, :), r.setup(it, :), r.vmean(it, :), r.dz(end, :)};
        plot(ax, r.x, rows{p}, '-', 'Color', colors{k}, 'LineWidth', 1.2, 'DisplayName', labels{k});
    end
    ylabel(ax, ylabels{p});
    grid(ax, 'on');
    box(ax, 'on');
    yl = get(ax, 'YLim');
    plot(ax, [170 170 NaN 300 300], [yl NaN yl], '--', 'Color', GREEN, 'DisplayName', 'edges of the vegetation stand');
    set(ax, 'YLim', yl, 'XLim', [0 420]);
    if p == 1
        legend(ax, 'show', 'Location', 'southwest');
        title(ax, sprintf(['02 Default mode with cshore.f options: roller, 20 deg waves, tide; transects at ' ...
              't = %.0f h (high tide)'], bare.time(it) / HOUR), 'FontSize', 10, 'FontWeight', 'normal');
    end
end
xlabel(ax, 'cross-shore distance x (m)');
figfile = cshore_savefig(fig, fullfile(FIGS, '02_default_options.png'));
RESULTS.ex02 = example_report('02', 'roller, oblique, tide, vegetation', 'cshore_f', run02, veg, figfile);
RESULTS.ex02.extra = struct('hrms_reduction_at_shoreface', max(bare.hrms(it, :) - veg.hrms(it, :)), ...
                            'max_alongshore_current', max(abs(bare.vmean(it, :))));


%% 03 Original cshore.f infile
folder = fullfile(CASES, '03_original_infile');
if exist(folder, 'dir') ~= 7, mkdir(folder); end
source = fullfile(SETUP.repo, 'examples', 'benchmarks', 'erdc_usace', 'cases');
copyfile(fullfile(source, 'lstf.infile'), fullfile(folder, 'infile'));
copyfile(fullfile(source, 'lstf_ref_OBPROF.txt'), fullfile(folder, 'fortran_final_profile.txt'));

run03 = cshore_run(fullfile(folder, 'infile'), 'verbose', VERBOSE);
res03 = cshore_read_results(folder);

fid = fopen(fullfile(folder, 'fortran_final_profile.txt'), 'r');
fortran = textscan(fid, '%f %f', 'HeaderLines', 1);
fclose(fid);
vs_fortran = max(abs(interp1(res03.x, res03.zb(end, :).', fortran{1}) - fortran{2}));
fprintf('  largest difference of the final bed, this run vs the FORTRAN program: %.2e m (the bed moved by up to %.3f m)\n', ...
        vs_fortran, max(abs(res03.dz(end, :))));

fig = figure('Color', 'w', 'Position', [80 80 720 700]);
ax = subplot(3, 1, 1);
plot(ax, res03.x, res03.hrms(end, :), '-', 'Color', BLUE, 'LineWidth', 1.2);
ylabel(ax, 'Hrms (m)');
title(ax, '03 An original cshore.f infile (LSTF laboratory case), run unchanged', 'FontSize', 10, 'FontWeight', 'normal');
grid(ax, 'on');
ax = subplot(3, 1, 2);
plot(ax, res03.x, res03.vmean(end, :), '-', 'Color', ORANGE, 'LineWidth', 1.2);
ylabel(ax, 'alongshore current (m/s)');
grid(ax, 'on');
ax = subplot(3, 1, 3);
hold(ax, 'on');
plot(ax, res03.x, res03.zb(1, :), '-', 'Color', GREY, 'DisplayName', 'initial bed');
plot(ax, res03.x, res03.zb(end, :), '-', 'Color', RED, 'LineWidth', 1.2, 'DisplayName', 'final bed (this run)');
plot(ax, fortran{1}, fortran{2}, 'o', 'Color', GREEN, 'MarkerSize', 3, 'DisplayName', 'final bed (FORTRAN cshore.f)');
plot(ax, res03.x, res03.eta(end, :), '-', 'Color', BLUE, 'LineWidth', 0.8, 'DisplayName', 'mean water level');
ylabel(ax, 'elevation (m)');
xlabel(ax, 'cross-shore distance x (m)');
grid(ax, 'on');
box(ax, 'on');
legend(ax, 'show', 'Location', 'northwest');
figfile = cshore_savefig(fig, fullfile(FIGS, '03_original_infile.png'));
RESULTS.ex03 = example_report('03', 'original cshore.f infile (LSTF)', 'cshore_f', run03, res03, figfile);
RESULTS.ex03.extra = struct('vs_fortran_max_dz', vs_fortran);


%% 04 Extended mode beside the default
[x, z] = example_sandy_profile();
[t, hrms, tp, swl] = example_storm('hours', 18);
base = {'swl', swl, 'friction', 0.015, 'sediment', struct('d50', 0.3e-3), 'hardbottom_z', -15, 'dx', 1};
case04f = cshore_new_case(x, z, t, hrms, tp, base{:}, 'title', '04 default mode');
case04e = cshore_new_case(x, z, t, hrms, tp, base{:}, 'mode', 'extended', ...
                          'title', '04 extended mode, extended defaults');
folders = {fullfile(CASES, '04_compare_default'), fullfile(CASES, '04_compare_extended')};
cshore_write_case(case04f, folders{1});
cshore_write_case(case04e, folders{2});
run04f = cshore_run(folders{1}, 'verbose', VERBOSE);
run04e = cshore_run(folders{2}, 'verbose', VERBOSE);
res04f = cshore_read_results(folders{1});
res04e = cshore_read_results(folders{2});
fprintf('  default : %d nodes, sediment budget residual %.1e m3/m\n', numel(res04f.x), run04f.residual);
fprintf('  extended: %d nodes, sediment budget residual %.1e m3/m\n', numel(res04e.x), run04e.residual);

fig = cshore_plot_compare({res04f, res04e}, {'default mode (cshore.f), 1 m grid', ...
                          'extended mode (0.1 m face band, slope failure)'}, ...
                          'title', '04 The same storm in the two modes');
figfile = cshore_savefig(fig, fullfile(FIGS, '04_default_vs_extended.png'));
RESULTS.ex04 = example_report('04', 'same beach, extended defaults', 'extended', run04e, res04e, figfile);
s04f = cshore_summary(res04f);
RESULTS.ex04.extra = struct('default_max_erosion', s04f.max_erosion, 'default_residual', run04f.residual, ...
                            'default_nodes', numel(res04f.x));


%% 05 Several grain sizes
[x, z] = example_sandy_profile();
[t, hrms, tp, swl] = example_storm('hours', 18);
case05 = cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'mode', 'extended', ...
    'friction', 0.015, 'sediment', struct('d50', 0.3e-3), 'hardbottom_z', -15, 'dx', 1, ...
    'grid', struct('dx_fine', 0), ...
    'multifraction', struct( ...
        'grain_sizes', [0.15e-3 0.30e-3 0.60e-3], ...
        'initial_fractions', [0.3 0.4 0.3], ...
        'transport_formula', 'size_adaptive', ...
        'nlayers', 3, 'layer_thickness', 0.10, ...
        'n_face_flux_smooth', 3), ...
    'title', '05 three sand sizes, extended mode');
folder = fullfile(CASES, '05_multigrain');
cshore_write_case(case05, folder);
run05 = cshore_run(folder, 'verbose', VERBOSE);
res05 = cshore_read_results(folder);

[lo, hi] = cshore_focus(res05);
fig = figure('Color', 'w', 'Position', [80 80 720 660]);
ax = subplot(3, 1, 1);
hold(ax, 'on');
plot(ax, res05.x, res05.zb(1, :), '-', 'Color', GREY, 'DisplayName', 'initial');
plot(ax, res05.x, res05.zb(end, :), '-', 'Color', RED, 'DisplayName', 'final');
ylabel(ax, 'elevation (m)');
legend(ax, 'show', 'Location', 'northwest');
title(ax, '05 Extended: three sand sizes -- the surface sorts during the storm', 'FontSize', 10, 'FontWeight', 'normal');
grid(ax, 'on'); box(ax, 'on'); set(ax, 'XLim', [lo hi]);
ax = subplot(3, 1, 2);
semilogy(ax, res05.x, res05.d50_surface(1, :) * 1e3, '-', 'Color', GREY, 'DisplayName', 'initial');
hold(ax, 'on');
semilogy(ax, res05.x, res05.d50_surface(end, :) * 1e3, '-', 'Color', RED, 'DisplayName', 'final');
ylabel(ax, 'surface mean grain size (mm)');
legend(ax, 'show', 'Location', 'northwest');
grid(ax, 'on'); set(ax, 'XLim', [lo hi]);
ax = subplot(3, 1, 3);
fr = squeeze(res05.fractions(end, :, :));
fr(isnan(fr)) = 0;
h = area(ax, res05.x, fr);
for k = 1:numel(h)
    set(h(k), 'DisplayName', sprintf('%g mm', res05.grain_sizes(k) * 1e3));
end
set(ax, 'YLim', [0 1], 'XLim', [lo hi]);
ylabel(ax, 'final surface fractions');
xlabel(ax, 'cross-shore distance x (m)');
legend(ax, 'show', 'Location', 'southwest', 'Orientation', 'horizontal');
figfile = cshore_savefig(fig, fullfile(FIGS, '05_multigrain.png'));
cshore_savefig(cshore_plot_bed_change(res05, 'title', '05 bed change in space and time (several grain sizes)'), fullfile(FIGS, '05_multigrain_bed_change.png'));
RESULTS.ex05 = example_report('05', 'three sand sizes (sorting)', 'extended', run05, res05, figfile);
active = abs(res05.dz(end, :)) > 0.05;
RESULTS.ex05.extra = struct('d50_surface_min_mm', min(res05.d50_surface(end, active)) * 1e3, ...
                            'd50_surface_max_mm', max(res05.d50_surface(end, active)) * 1e3);


%% 06 Permafrost bluff
x = (0:2:360).';
z = interp1([0 120 240 292 304 309 360], [-8.0 -4.0 -1.0 0.6 1.0 5.0 5.3], x);
t = (0:0.25:40).' * DAY;
days = t / DAY;
pulse = @(d0, len) (days > d0 & days < d0 + len) .* sin(pi * (days - d0) / len) .^ 2;
storms = pulse(16.0, 2.5) + pulse(31.0, 3.0);
hrms = 0.25 + 1.05 * storms;
tp = 5.0 + 3.0 * storms;
swl = 0.1 + 1.1 * storms;
T_air = 2.0 + 9.0 * sin(pi * days / 40.0) + 2.5 * sin(2 * pi * days);
T_water = 1.0 + 5.0 * sin(pi * days / 40.0);

case06 = cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'mode', 'extended', ...
    'friction', 0.03, ...
    'sediment', struct('d50', 0.2e-3), ...
    'dx', 1, ...
    'slopes', struct('tanphi_dry', 1.2), ...
    'thermal', struct( ...
        'time', t, 'T_air', T_air, 'T_water', T_water, ...
        'T_init', -6.0, 'T_lower', -6.0, ...
        'nz', 30, 'dz', 0.1, ...
        'moisture', 0.40, ...
        'k_frozen', 2.0, 'k_thawed', 1.2), ...
    'title', '06 permafrost bluff, thermal model');
folder = fullfile(CASES, '06_permafrost_bluff');
cshore_write_case(case06, folder);
run06 = cshore_run(folder, 'verbose', VERBOSE, 'snapshots', 80);
res06 = cshore_read_results(folder);

dd = res06.time / DAY;
fig = figure('Color', 'w', 'Position', [80 80 720 580]);
ax = subplot(2, 1, 1);
pcolor(ax, res06.x, dd, res06.thaw_depth);
shading(ax, 'flat');
colormap(ax, flipud(hot(64)));
cb = colorbar(ax);
ylabel(cb, 'thaw depth (m)');
set(ax, 'XLim', [200 360], 'Layer', 'top');
xlabel(ax, 'cross-shore distance x (m)');
ylabel(ax, 'time (days)');
title(ax, '06 Extended: permafrost bluff -- thaw depth through a 40-day open-water season (storms on days 16-18 and 31-34)', ...
      'FontSize', 10, 'FontWeight', 'normal');
ax = subplot(2, 1, 2);
hold(ax, 'on');
at_x = [330 300];
colors = {BLUE, ORANGE};
for k = 1:2
    [~, j] = min(abs(res06.x - at_x(k)));
    plot(ax, dd, res06.thaw_depth(:, j), '-', 'Color', colors{k}, 'LineWidth', 1.2, ...
         'DisplayName', sprintf('thaw depth at x = %.0f m', res06.x(j)));
end
xlabel(ax, 'time (days)');
ylabel(ax, 'thaw depth (m)');
grid(ax, 'on'); box(ax, 'on');
legend(ax, 'show', 'Location', 'northwest');
cshore_savefig(fig, fullfile(FIGS, '06_permafrost_thaw.png'));
fig = cshore_plot_profile(res06, 'xlim', [270 330], 'ylim', [-1 6], ...
    'title', '06 Permafrost bluff after two storms: erosion is limited to the thawed layer');
figfile = cshore_savefig(fig, fullfile(FIGS, '06_permafrost_bluff.png'));
RESULTS.ex06 = example_report('06', 'permafrost bluff, thermal model', 'extended', run06, res06, figfile);
[~, j] = min(abs(res06.x - 330));
RESULTS.ex06.extra = struct('thaw_depth_tundra_start', res06.thaw_depth(1, j), ...
                            'thaw_depth_tundra_max', max(res06.thaw_depth(:, j)));


%% 07 Gravel beach
x = (0:1:260).';
z = interp1([0 150 190 222 230 260], [-10.0 -3.0 0.0 4.0 4.5 4.6], x);
[t, hrms, tp, swl] = example_storm('hours', 24, 'hrms_calm', 0.6, 'hrms_peak', 1.6, 'tp_calm', 7, 'tp_peak', 9, ...
                                   'swl_calm', 0.2, 'surge_peak', 0.9);
gravel = {'swl', swl, 'mode', 'extended', 'friction', 0.10, ...
          'sediment', struct('d50', 0.012, 'blp', 1e-3, 'effb', 0.003, 'efff', 0.006), ...
          'hardbottom_z', -12, 'dx', 1, ...
          'slopes', struct('tanphi_dry', 0.7), ...
          'grid', struct('dx_fine', 0), ...
          'multifraction', struct('grain_sizes', [0.006 0.02], 'initial_fractions', [0.6 0.4], ...
                                  'transport_formula', 'size_adaptive', 'n_face_flux_smooth', 3)};
case07a = cshore_new_case(x, z, t, hrms, tp, gravel{:}, 'title', '07 gravel beach, no wave skewness');
case07b = cshore_new_case(x, z, t, hrms, tp, gravel{:}, ...
                          'wave_nonlinearity', struct('skewness', 1.0, 'asymmetry', 0.0), ...
                          'title', '07 gravel beach, wave skewness on');
folders = {fullfile(CASES, '07_gravel_no_skewness'), fullfile(CASES, '07_gravel_skewness')};
cshore_write_case(case07a, folders{1});
cshore_write_case(case07b, folders{2});
cshore_run(folders{1}, 'verbose', VERBOSE);
run07 = cshore_run(folders{2}, 'verbose', VERBOSE);
res07a = cshore_read_results(folders{1});
res07b = cshore_read_results(folders{2});
fig = cshore_plot_compare({res07a, res07b}, {'no wave skewness', 'wave skewness = 1.0'}, ...
    'xlim', [140 240], 'ylim', [-4 5], ...
    'title', '07 Extended: gravel beach (6 and 20 mm) in a 24 h storm: gravel moves onshore into a berm');
figfile = cshore_savefig(fig, fullfile(FIGS, '07_gravel_beach.png'));
RESULTS.ex07 = example_report('07', 'gravel beach, skewness', 'extended', run07, res07b, figfile);
s07a = cshore_summary(res07a);
RESULTS.ex07.extra = struct('berm_no_skewness', s07a.max_accretion, ...
                            'berm_skewness', RESULTS.ex07.summary.max_accretion);


%% 08 Fine grid band and dry-slope failure
x = (0:1:300).';
z = interp1([0 200 240 258 259.5 300], [-7.0 -1.5 0.8 1.6 5.5 5.8], x);
[t, hrms, tp, swl] = example_storm('hours', 12, 'hrms_calm', 0.6, 'hrms_peak', 1.3, 'swl_calm', 0.3, 'surge_peak', 0.9);
base = {'swl', swl, 'mode', 'extended', 'friction', 0.015, 'sediment', struct('d50', 0.3e-3), ...
        'hardbottom_z', -12, 'dx', 1, ...
        'grid', struct('dx_fine', 0.1, 'refine_z0', 0.0, 'refine_z1', 5.0, 'refine_margin_landward', 12.0, ...
                       'transition_length', 5.0)};
case08a = cshore_new_case(x, z, t, hrms, tp, base{:}, 'slopes', struct('tanphi_dry', 0.6), ...
                          'title', '08 scarp, dry failure at tanphi_dry = 0.6');
case08b = cshore_new_case(x, z, t, hrms, tp, base{:}, 'slopes', struct('tanphi_dry', 2.0), ...
                          'title', '08 scarp, dry failure at tanphi_dry = 2.0');
folders = {fullfile(CASES, '08_scarp_tanphi_dry_0.6'), fullfile(CASES, '08_scarp_tanphi_dry_2.0')};
cshore_write_case(case08a, folders{1});
cshore_write_case(case08b, folders{2});
run08 = cshore_run(folders{1}, 'verbose', VERBOSE);
cshore_run(folders{2}, 'verbose', VERBOSE);
res08a = cshore_read_results(folders{1});
res08b = cshore_read_results(folders{2});
spacing = diff(res08a.x);
fprintf('  grid: %d nodes, spacing %.2f m offshore to %.2f m on the face\n', numel(res08a.x), max(spacing), min(spacing));

fig = cshore_plot_compare({res08a, res08b}, {'tanphi_dry = 0.6 (loose dry sand)', 'tanphi_dry = 2.0 (a face that stands)'}, ...
    'xlim', [235 285], 'ylim', [0 6.5], ...
    'title', '08 Extended: a scarped dune on a 0.1 m face band; the dry failure angle sets how the scarp retreats');
figfile = cshore_savefig(fig, fullfile(FIGS, '08_scarp_fine_band.png'));
RESULTS.ex08 = example_report('08', 'fine band + dry slope failure', 'extended', run08, res08a, figfile);
s08a = cshore_summary(res08a, 4.5);
s08b = cshore_summary(res08b, 4.5);
RESULTS.ex08.extra = struct('min_spacing', min(spacing), 'max_spacing', max(spacing), ...
                            'crest_retreat_06', s08a.contour_retreat, 'crest_retreat_20', s08b.contour_retreat);


%% 09 What a refusal looks like
[x, z] = example_sandy_profile();
[t, hrms, tp, swl] = example_storm('hours', 6);
refusals = {};
identifiers = {};

fprintf('(a) caught in MATLAB, before Julia starts:\n');
try
    cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'friction', 0.015, 'sediment', struct('d50', 0.3e-3), ...
        'hardbottom_z', -15, ...
        'slopes', struct('tanphi_dry', 0.8), ...
        'multifraction', struct('grain_sizes', [0.2e-3 0.5e-3], 'initial_fractions', [0.5 0.5]));
catch err
    refusals{end + 1} = err.message;
    identifiers{end + 1} = err.identifier;
    fprintf('%s\n', err.message);
end

fprintf('(b) refused by the model: an extended file whose `mode` line was commented out\n');
ok = cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'mode', 'extended', 'friction', 0.015, ...
                     'sediment', struct('d50', 0.3e-3), 'hardbottom_z', -15, 'slopes', struct('tanphi_dry', 0.8));
folder = fullfile(CASES, '09_refusal');
path09 = cshore_write_case(ok, folder);
text09 = strrep(fileread(path09), 'mode = "extended"', '# mode = "extended"   <- commented out for this example');
fid = fopen(path09, 'w');
fwrite(fid, text09);
fclose(fid);
try
    cshore_run(folder, 'verbose', false);
catch err
    refusals{end + 1} = err.message;
    identifiers{end + 1} = err.identifier;
    fprintf('%s\n', err.message);
end

fprintf('(c) a misspelt setting is caught too:\n');
try
    cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'friction', 0.015, ...
                    'sediment', struct('d50', 0.3e-3, 'efb', 0.01), 'hardbottom_z', -15);
catch err
    refusals{end + 1} = err.message;
    identifiers{end + 1} = err.identifier;
    fprintf('%s\n', err.message);
end
fprintf('(d) and a movable bed without an erosion bound:\n');
try
    cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'friction', 0.015, 'sediment', struct('d50', 0.3e-3));
catch err
    refusals{end + 1} = err.message;
    identifiers{end + 1} = err.identifier;
    fprintf('%s\n', err.message);
end

fig = figure('Color', 'w', 'Position', [80 80 860 210]);
axes('Position', [0.03 0.03 0.94 0.90], 'Visible', 'off');
text(0, 1, ['09 What a refusal looks like (the script goes on)' char(10) char(10) ...
            '(a) from cshore_new_case, before Julia starts:' char(10) refusals{1} char(10) char(10) ...
            '(b) from the model, reading a file without the mode key:' char(10) refusals{2}], ...
     'VerticalAlignment', 'top', 'FontName', 'FixedWidth', 'FontSize', 8, 'Interpreter', 'none');
figfile = cshore_savefig(fig, fullfile(FIGS, '09_refusal.png'));
RESULTS.ex09 = struct('title', 'refusal of an extended-only setting', 'mode', 'cshore_f', 'figure', figfile);
RESULTS.ex09.refusals = refusals;
RESULTS.ex09.identifiers = identifiers;


%% 10 Parameter sweep
[x, z] = example_sandy_profile();
[t, hrms, tp, swl] = example_storm('hours', 18);
case10 = cshore_new_case(x, z, t, hrms, tp, 'swl', swl, 'friction', 0.015, 'sediment', struct('d50', 0.3e-3), ...
                         'hardbottom_z', -15, 'dx', 1, 'title', '10 sweep of sediment.effb');
values = [0.002 0.005 0.010];
res10 = cell(1, numel(values));
labels = cell(1, numel(values));
eroded = zeros(1, numel(values));
for k = 1:numel(values)
    c = case10;
    c.sediment.effb = values(k);
    cshore_check_case(c);
    folder = fullfile(CASES, '10_sweep_effb', sprintf('effb_%g', values(k)));
    cshore_write_case(c, folder);
    run10 = cshore_run(folder, 'verbose', false);
    res10{k} = cshore_read_results(folder);
    s = cshore_summary(res10{k});
    eroded(k) = s.eroded_volume;
    labels{k} = sprintf('effb = %g', values(k));
    fprintf('  effb = %-6g max erosion %.2f m, eroded volume %.1f m3/m, model time %.1f s\n', values(k), ...
            s.max_erosion, s.eroded_volume, run10.wall_s);
end
fig = cshore_plot_compare(res10, labels, 'title', '10 Parameter sweep: breaking efficiency effb (default mode)');
figfile = cshore_savefig(fig, fullfile(FIGS, '10_sweep_effb.png'));
RESULTS.ex10 = example_report('10', 'sweep of effb, 3 runs', 'cshore_f', run10, res10{end}, figfile);
RESULTS.ex10.extra = struct('eroded_volume', eroded);


%% 11 Wind-blown sand
[x, z] = example_sandy_profile('dune_crest', 5.0, 'berm', 1.8, 'berm_width', 40, 'length', 420);
t = (0:1:48).' * HOUR;
tide = 0.5 * sin(2 * pi * t / (12.42 * HOUR));
w10 = 9.0 + 9.0 * sin(pi * t / t(end)) .^ 2;
calm = {'swl', tide, 'mode', 'extended', 'friction', 0.015, 'sediment', struct('d50', 0.25e-3), ...
        'hardbottom_z', -15, 'dx', 1};
case11a = cshore_new_case(x, z, t, 0.25, 5.0, calm{:}, 'title', '11 low waves and tide, no wind');
case11b = cshore_new_case(x, z, t, 0.25, 5.0, calm{:}, ...
    'wind', struct('time', t, 'w10', w10, 'wangle', 0, 'windcd', 0), ...
    'aeolian', struct('z_contour', 2.2, ...
                      'dune_decay_length', 6.0, ...
                      'deposition_shape', 'exponential'), ...
    'title', '11 low waves and tide, onshore wind: aeolian transport');
folders = {fullfile(CASES, '11_no_wind'), fullfile(CASES, '11_aeolian')};
cshore_write_case(case11a, folders{1});
cshore_write_case(case11b, folders{2});
cshore_run(folders{1}, 'verbose', VERBOSE);
run11 = cshore_run(folders{2}, 'verbose', VERBOSE);
res11a = cshore_read_results(folders{1});
res11b = cshore_read_results(folders{2});
fig = cshore_plot_compare({res11a, res11b}, {'waves and tide only', 'with 48 h of onshore wind, 9-18 m/s'}, ...
    'xlim', [300 420], 'ylim', [-1.5 6], ...
    'title', '11 Extended: wind-blown sand leaves the beach and settles at the vegetation line (z = 2.2 m)');
figfile = cshore_savefig(fig, fullfile(FIGS, '11_aeolian.png'));
RESULTS.ex11 = example_report('11', 'aeolian transport', 'extended', run11, res11b, figfile);
dune = res11b.x.' > 392;
gain_wind = sum(res11b.dz(end, dune) .* gradient(res11b.x(dune).'));
dune = res11a.x.' > 392;
gain_calm = sum(res11a.dz(end, dune) .* gradient(res11a.x(dune).'));
RESULTS.ex11.extra = struct('dune_gain_wind', gain_wind, 'dune_gain_no_wind', gain_calm);
fprintf('  sand gained by the dune: %.2f m3/m with wind, %.2f m3/m without\n', gain_wind, gain_calm);


%% 12 Hard bottom and porous layer
[x, z] = example_sandy_profile();
[t, hrms, tp, swl] = example_storm('hours', 18);
revetment = -Inf(size(x));
inside = x >= 384 & x <= 410;
revetment(inside) = z(inside) - 0.2;
sand = {'swl', swl, 'friction', 0.015, 'sediment', struct('d50', 0.3e-3, 'effb', 0.01), 'hardbottom_z', -15, 'dx', 1};
case12a = cshore_new_case(x, z, t, hrms, tp, sand{:}, 'title', '12 dune without the revetment');
case12b = cshore_new_case(x, z, t, hrms, tp, sand{:}, 'hardbottom', revetment, ...
                          'title', '12 dune with a buried revetment (hard bottom)');
[t2, hrms2, tp2, swl2] = example_storm('hours', 18, 'hrms_peak', 1.5, 'surge_peak', 1.0);
stone = x >= 340 & x <= 404;
z_bottom = z;
z_bottom(stone) = z(stone) - 1.0;
case12c = cshore_new_case(x, z, t2, hrms2, tp2, 'swl', swl2, 'friction', 0.015, 'dx', 1, ...
                          'porous', struct('x', x, 'z_bottom', z_bottom, 'porosity', 0.4, 'stone_diameter', 0.2), ...
                          'title', '12 porous stone layer on a fixed bed');
case12d = cshore_new_case(x, z, t2, hrms2, tp2, 'swl', swl2, 'friction', 0.015, 'dx', 1, ...
                          'title', '12 the same fixed bed without stone');
cases12 = {case12a, case12b, case12c, case12d};
folders = {fullfile(CASES, '12_no_revetment'), fullfile(CASES, '12_revetment'), ...
           fullfile(CASES, '12_porous_layer'), fullfile(CASES, '12_fixed_bed')};
r12 = cell(1, 4);
runs12 = cell(1, 4);
for k = 1:4
    cshore_write_case(cases12{k}, folders{k});
    runs12{k} = cshore_run(folders{k}, 'verbose', VERBOSE);
    r12{k} = cshore_read_results(folders{k});
end

fig = figure('Color', 'w', 'Position', [80 80 720 660]);
ax = subplot(2, 1, 1);
hold(ax, 'on');
plot(ax, x, z, '-', 'Color', GREY, 'DisplayName', 'initial');
plot(ax, r12{1}.x, r12{1}.zb(end, :), '-', 'Color', RED, 'LineWidth', 1.2, 'DisplayName', 'final, sand only');
plot(ax, r12{2}.x, r12{2}.zb(end, :), '-', 'Color', BLUE, 'LineWidth', 1.2, 'DisplayName', 'final, with the revetment');
plot(ax, x(inside), revetment(inside), 'k--', 'LineWidth', 1.5, 'DisplayName', 'revetment (hard bottom)');
set(ax, 'XLim', [350 420], 'YLim', [0 7]);
ylabel(ax, 'elevation (m)');
xlabel(ax, 'cross-shore distance x (m)');
title(ax, '12 Default mode: a buried revetment (hardbottom) holds the dune front; the sand in front of its toe scours', ...
      'FontSize', 10, 'FontWeight', 'normal');
grid(ax, 'on'); box(ax, 'on');
legend(ax, 'show', 'Location', 'northwest');
ax = subplot(2, 1, 2);
hold(ax, 'on');
tt = r12{3}.time / HOUR;
plot(ax, tt, r12{4}.twl_R2, '-', 'Color', RED, 'LineWidth', 1.2, 'DisplayName', '2 % total water level, no stone');
plot(ax, tt, r12{3}.twl_R2, '-', 'Color', BLUE, 'LineWidth', 1.2, 'DisplayName', '2 % total water level, porous stone layer');
plot(ax, tt, r12{4}.runup_z, '--', 'Color', RED, 'LineWidth', 0.8, 'DisplayName', 'swash limit (thin film), no stone');
plot(ax, tt, r12{3}.runup_z, '--', 'Color', BLUE, 'LineWidth', 0.8, 'DisplayName', 'swash limit (thin film), stone layer');
plot(ax, tt, r12{3}.swl, ':', 'Color', GREY, 'DisplayName', 'still-water level');
xlabel(ax, 'time (hours)');
ylabel(ax, 'elevation (m)');
title(ax, 'a porous stone layer (IPERM) on a fixed bed lowers the run-up', 'FontSize', 10, 'FontWeight', 'normal');
grid(ax, 'on'); box(ax, 'on');
legend(ax, 'show', 'Location', 'southoutside', 'NumColumns', 2);
figfile = cshore_savefig(fig, fullfile(FIGS, '12_structures.png'));
RESULTS.ex12 = example_report('12', 'hard bottom + porous layer', 'cshore_f', runs12{2}, r12{2}, figfile);
front = r12{1}.x.' >= 390 & r12{1}.x.' <= 408;
RESULTS.ex12.extra = struct('dune_front_erosion_no_revetment', -min(r12{1}.dz(end, front)), ...
                            'dune_front_erosion_revetment', -min(r12{2}.dz(end, front)), ...
                            'max_R2_no_stone', max(r12{4}.R2), 'max_R2_stone', max(r12{3}.R2));
disp(RESULTS.ex12.extra);


%% 13 Beach water table
[x, z] = example_sandy_profile('dune_crest', 5.0, 'berm', 1.8, 'berm_width', 40, 'length', 420);
t = (0:1:144).' * HOUR;
tide = 1.0 * sin(2 * pi * t / (12.42 * HOUR));
base = {'swl', tide, 'mode', 'extended', 'friction', 0.015, 'sediment', struct('d50', 0.25e-3), ...
        'options', struct('iprofl', 0), 'dx', 1, 'grid', struct('dx_fine', 0)};
aquifer = struct('K', 5e-4, 'ne', 0.3, 'D', 5.0);
inland = aquifer;
inland.gw_eta_landward = 1.5;
case13a = cshore_new_case(x, z, t, 0.4, 7.0, base{:}, 'groundwater', aquifer, ...
                          'title', '13 water table, closed landward edge');
case13b = cshore_new_case(x, z, t, 0.4, 7.0, base{:}, 'groundwater', inland, ...
                          'title', '13 water table, inland level 1.5 m');
folders = {fullfile(CASES, '13_gw_closed'), fullfile(CASES, '13_gw_inland')};
cshore_write_case(case13a, folders{1});
cshore_write_case(case13b, folders{2});
cshore_run(folders{1}, 'verbose', VERBOSE);
run13 = cshore_run(folders{2}, 'verbose', VERBOSE);
r13 = {cshore_read_results(folders{1}), cshore_read_results(folders{2})};
last = r13{1}.time > t(end) - 12.42 * HOUR;
[~, ix] = min(abs(r13{1}.x - 385));
colors = {BLUE, GREEN};
labels = {'closed landward edge', 'inland level 1.5 m'};
fig = figure('Color', 'w', 'Position', [80 80 720 580]);
ax = subplot(2, 1, 1);
hold(ax, 'on');
for k = 1:2
    res = r13{k};
    wt = min(res.water_table, res.zb);
    lo = min(wt(last, :), [], 1);
    hi = max(wt(last, :), [], 1);
    patch(ax, [res.x.' fliplr(res.x.')], [lo fliplr(hi)], colors{k}, 'FaceAlpha', 0.35, 'EdgeColor', 'none', ...
          'DisplayName', ['water table over the last tide, ' labels{k}]);
end
plot(ax, x, z, 'k-', 'LineWidth', 1.5, 'DisplayName', 'bed');
plot(ax, [300 420 NaN 300 420], [1 1 NaN -1 -1], ':', 'Color', [0.5 0.5 0.5], 'DisplayName', 'high and low tide');
set(ax, 'XLim', [300 420], 'YLim', [-2 6]);
xlabel(ax, 'cross-shore distance (m)');
ylabel(ax, 'elevation (m)');
legend(ax, 'show', 'Location', 'northwest');
title(ax, '13 Extended: beach water table under a 1 m tide', 'FontSize', 10, 'FontWeight', 'normal');
box(ax, 'on');
ax = subplot(2, 1, 2);
hold(ax, 'on');
plot(ax, t / HOUR, tide, '-', 'Color', [0.6 0.6 0.6], 'DisplayName', 'tide (the input)');
for k = 1:2
    plot(ax, r13{k}.time / HOUR, r13{k}.water_table(:, ix), '-', 'Color', colors{k}, 'LineWidth', 1.2, ...
         'DisplayName', ['water table at x = 385 m, ' labels{k}]);
end
xlabel(ax, 'time (h)');
ylabel(ax, 'elevation (m)');
legend(ax, 'show', 'Location', 'southeast');
grid(ax, 'on'); box(ax, 'on');
figfile = cshore_savefig(fig, fullfile(FIGS, '13_groundwater.png'));
RESULTS.ex13 = example_report('13', 'beach water table', 'extended', run13, r13{2}, figfile);
RESULTS.ex13.extra = struct('berm_table_closed', mean(r13{1}.water_table(last, ix)), ...
                            'berm_table_inland', mean(r13{2}.water_table(last, ix)), ...
                            'berm_table_range', max(r13{1}.water_table(last, ix)) - min(r13{1}.water_table(last, ix)));
disp(RESULTS.ex13.extra);


%% 99 Summary
fprintf('\nExamples run in this session:\n');
keys = sort(fieldnames(RESULTS));
for k = 1:numel(keys)
    e = RESULTS.(keys{k});
    if isfield(e, 'summary')
        fprintf('  %s  %-36s %-9s model %6.1f s  %5d nodes  erosion %.2f m  deposition %.2f m\n', keys{k}(3:4), ...
                e.title, e.mode, e.run.wall_s, e.summary.nodes, e.summary.max_erosion, e.summary.max_accretion);
    else
        fprintf('  %s  %s\n', keys{k}(3:4), e.title);
    end
end
