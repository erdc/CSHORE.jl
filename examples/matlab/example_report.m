function e = example_report(number, name, mode, run, res, figure_file)
%EXAMPLE_REPORT  Print the key numbers of one example; return them as a struct.
%   e = example_report('01', 'sand beach', 'cshore_f', run, res, figure_file)
s = cshore_summary(res);
e = struct();
e.title = name;
e.mode = mode;
e.run = run;
e.res = res;
e.summary = s;
e.figure = figure_file;
fprintf(['  [%s] %s: mode %s, %d nodes, %.1f s model time, max erosion %.2f m at x = %.0f m, ' ...
         'max deposition %.2f m at x = %.0f m\n'], number, name, mode, s.nodes, run.wall_s, s.max_erosion, ...
        s.x_max_erosion, s.max_accretion, s.x_max_accretion);
end
