T_ROOT = fileparts(which('cshore_new_case'));
if isempty(T_ROOT)
    error('Make examples/matlab the current folder (cd), or add it to the MATLAB path.');
end
if ~exist('ONLY', 'var')
    ONLY = {};
end
T_VISIBLE = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
setenv('CSHORE_EXAMPLES_QUIET', '1');
BUDGET_TOL = 1e-6;
RESULTS = struct();
T_CELLS = regexp(fileread(fullfile(T_ROOT, 'examples.m')), '^%% ', 'split', 'lineanchors');
T_TABLE = {};
T_FAILED = 0;
T_START = tic;
for T_K = 2:numel(T_CELLS)
    T_HEAD = regexp(T_CELLS{T_K}, '^(\d\d) ([^\r\n]*)', 'tokens', 'once');
    if isempty(T_HEAD) || strcmp(T_HEAD{1}, '99')
        continue
    end
    T_NUM = T_HEAD{1};
    T_NAME = strtrim(regexprep(T_HEAD{2}, '-+\s*$', ''));
    if ~strcmp(T_NUM, '00') && ~isempty(ONLY) && ~any(strcmp(T_NUM, ONLY))
        continue
    end
    fprintf('\n=== %s %s\n', T_NUM, T_NAME);
    T_PROBLEMS = {};
    T_CLOCK = tic;
    try
        eval(['%% ' T_CELLS{T_K}]);
    catch T_ERR
        T_PROBLEMS{end + 1} = ['stopped with an error: ' T_ERR.message]; %#ok<SAGROW>
    end
    T_SECONDS = toc(T_CLOCK);
    close all
    if strcmp(T_NUM, '00')
        if ~isempty(T_PROBLEMS)
            set(0, 'DefaultFigureVisible', T_VISIBLE);
            error('The setup section failed: %s', T_PROBLEMS{1});
        end
        continue
    end
    T_KEY = ['ex' T_NUM];
    T_ROW = {T_NUM, T_NAME, '', NaN, NaN, NaN, NaN, T_SECONDS};
    if isempty(T_PROBLEMS) && ~isfield(RESULTS, T_KEY)
        T_PROBLEMS{end + 1} = 'the example left no entry in RESULTS'; %#ok<SAGROW>
    end
    if isempty(T_PROBLEMS)
        T_E = RESULTS.(T_KEY);
        T_ROW{3} = T_E.mode;
        if exist(T_E.figure, 'file') ~= 2
            T_PROBLEMS{end + 1} = 'no figure was written'; %#ok<SAGROW>
        end
        if isfield(T_E, 'res')
            T_R = T_E.res;
            T_CHANGE = max(abs(T_R.dz(end, :)));
            T_ROW(4:7) = {T_E.summary.nodes, T_E.summary.max_erosion, T_E.summary.max_accretion, T_E.run.residual};
            if ~all(isfinite(T_R.zb(:)))
                T_PROBLEMS{end + 1} = 'the bed holds NaN or infinite values'; %#ok<SAGROW>
            end
            T_H = T_R.hrms(2:end, :);
            T_W = T_R.eta(2:end, :);
            if ~any(isfinite(T_H(:))) || max(abs(T_H(:))) > 50 || ~any(isfinite(T_W(:))) || max(abs(T_W(:))) > 50
                T_PROBLEMS{end + 1} = 'the wave height or the water level is not plausible'; %#ok<SAGROW>
            end
            if numel(T_R.time) < 2
                T_PROBLEMS{end + 1} = 'only one time step was saved'; %#ok<SAGROW>
            end
            if T_E.run.morphodynamic
                if T_CHANGE < 1e-3
                    T_PROBLEMS{end + 1} = 'the bed did not move'; %#ok<SAGROW>
                end
                if T_CHANGE > 6
                    T_PROBLEMS{end + 1} = sprintf('the bed moved by %.1f m, more than is plausible here', T_CHANGE); %#ok<SAGROW>
                end
                if strcmp(T_E.mode, 'extended') && ~(abs(T_E.run.residual) <= BUDGET_TOL)
                    T_PROBLEMS{end + 1} = sprintf('the sediment budget does not close: residual %.2e m3/m', T_E.run.residual); %#ok<SAGROW>
                end
            end
            if ~strcmp(T_E.run.mode, T_E.mode)
                T_PROBLEMS{end + 1} = sprintf('the run reports mode %s, expected %s', T_E.run.mode, T_E.mode); %#ok<SAGROW>
            end
        end
        T_X = struct();
        if isfield(T_E, 'extra')
            T_X = T_E.extra;
        end
        T_BAD = '';
        switch T_NUM
            case '01'
                if ~(T_E.summary.x_max_erosion > 355 && T_E.summary.x_max_erosion < 400)
                    T_BAD = 'the largest erosion is not on the dune front';
                elseif ~(T_E.summary.x_max_accretion < T_E.summary.x_max_erosion)
                    T_BAD = 'the deposit is not seaward of the erosion';
                end
            case '02'
                if ~(T_X.hrms_reduction_at_shoreface > 0.05)
                    T_BAD = 'the vegetation did not damp the waves';
                elseif ~(T_X.max_alongshore_current > 0.1)
                    T_BAD = 'oblique waves drove no alongshore current';
                end
            case '03'
                if ~(T_X.vs_fortran_max_dz < 1e-3)
                    T_BAD = sprintf('the run differs from the FORTRAN result by %.2e m', T_X.vs_fortran_max_dz);
                end
            case '04'
                if ~(T_E.summary.nodes > T_X.default_nodes)
                    T_BAD = 'extended mode did not refine the grid at the face';
                end
            case '05'
                if ~isfield(T_E.res, 'fractions')
                    T_BAD = 'no composition in the output';
                elseif ~(T_X.d50_surface_max_mm - T_X.d50_surface_min_mm > 0.02)
                    T_BAD = 'the surface did not sort';
                else
                    T_SUM = sum(T_E.res.fractions(end, :, :), 3);
                    if max(abs(T_SUM(isfinite(T_SUM)) - 1)) > 1e-6
                        T_BAD = 'surface fractions do not sum to 1';
                    end
                end
            case '06'
                if ~isfield(T_E.res, 'thaw_depth')
                    T_BAD = 'no thaw depth in the output';
                elseif ~(T_X.thaw_depth_tundra_max > T_X.thaw_depth_tundra_start + 0.2)
                    T_BAD = 'the thaw depth did not grow through the summer';
                elseif ~(T_X.thaw_depth_tundra_max < 2.5)
                    T_BAD = 'the thaw depth is implausibly large';
                end
            case '07'
                if ~(T_X.berm_skewness > T_X.berm_no_skewness && T_X.berm_no_skewness > 0.05)
                    T_BAD = 'wave skewness did not add to the onshore gravel transport';
                end
            case '08'
                if ~(T_X.min_spacing < 0.11)
                    T_BAD = 'no 0.1 m band in the grid';
                elseif ~(T_X.crest_retreat_06 > T_X.crest_retreat_20)
                    T_BAD = 'a weaker dry face did not retreat further';
                end
            case '09'
                T_M = T_E.refusals;
                if numel(T_M) ~= 4
                    T_BAD = sprintf('expected 4 caught errors, got %d', numel(T_M));
                elseif ~isequal(T_E.identifiers, {'cshore:refusal', 'cshore:refusal', 'cshore:input', 'cshore:input'})
                    T_BAD = ['the error identifiers are not refusal, refusal, input, input: ' strjoin(T_E.identifiers, ', ')];
                elseif isempty(strfind(T_M{1}, 'tanphi_dry')) || isempty(strfind(T_M{1}, 'extended')) || ...
                       isempty(strfind(T_M{2}, 'tanphi_dry')) || isempty(strfind(T_M{2}, 'mode')) %#ok<STREMP>
                    T_BAD = 'the refusal messages do not name the setting and the mode';
                end
            case '10'
                if ~(T_X.eroded_volume(1) < T_X.eroded_volume(2) && T_X.eroded_volume(2) < T_X.eroded_volume(3))
                    T_BAD = 'the eroded volume does not grow with effb';
                end
            case '11'
                if ~(T_X.dune_gain_wind > 0.3 && abs(T_X.dune_gain_no_wind) < 0.05)
                    T_BAD = 'the wind did not move sand to the dune';
                end
            case '12'
                if ~(T_X.dune_front_erosion_revetment < min(0.25, T_X.dune_front_erosion_no_revetment - 0.1))
                    T_BAD = 'the revetment did not limit the erosion to its sand cover';
                elseif ~(T_X.max_R2_stone < T_X.max_R2_no_stone - 0.2)
                    T_BAD = 'the porous layer did not lower the run-up';
                end
            case '13'
                if ~isfield(T_E.res, 'water_table')
                    T_BAD = 'no water table in the output';
                elseif ~(T_X.berm_table_closed > 0 && T_X.berm_table_closed < 1)
                    T_BAD = 'the water table under the berm is not perched between mean sea level and high tide';
                elseif ~(T_X.berm_table_inland > T_X.berm_table_closed + 0.1)
                    T_BAD = 'an inland water level did not raise the water table';
                elseif ~(T_X.berm_table_range < 2)
                    T_BAD = 'the water table under the berm swings as much as the tide';
                end
        end
        if ~isempty(T_BAD)
            T_PROBLEMS{end + 1} = T_BAD; %#ok<SAGROW>
        end
    end
    if isempty(T_PROBLEMS)
        fprintf('  PASS (%.0f s)\n', T_SECONDS);
    else
        T_FAILED = T_FAILED + 1;
        fprintf('  FAIL: %s\n', strjoin(T_PROBLEMS, '; '));
    end
    T_ROW{9} = T_PROBLEMS;
    T_TABLE(end + 1, :) = T_ROW; %#ok<SAGROW>
end
set(0, 'DefaultFigureVisible', T_VISIBLE);

fprintf('\n%-3s %-58s %-9s %6s %8s %8s %10s %7s  %s\n', '#', 'example', 'mode', 'nodes', 'erosion', 'deposit', 'budget', 'time', 'result');
for T_K = 1:size(T_TABLE, 1)
    T_ROW = T_TABLE(T_K, :);
    T_TEXT = 'PASS';
    if ~isempty(T_ROW{9})
        T_TEXT = ['FAIL: ' strjoin(T_ROW{9}, '; ')];
    end
    fprintf('%-3s %-58s %-9s %6.0f %8.2f %8.2f %10.1e %6.0fs  %s\n', T_ROW{1}, T_ROW{2}(1:min(58, numel(T_ROW{2}))), ...
            T_ROW{3}, T_ROW{4}, T_ROW{5}, T_ROW{6}, T_ROW{7}, T_ROW{8}, T_TEXT);
end
fprintf(['%d of %d examples passed in %.0f s. erosion / deposit = largest bed change (m); budget = sediment budget ' ...
         'residual (m3/m; checked in mode extended only).\n'], size(T_TABLE, 1) - T_FAILED, size(T_TABLE, 1), toc(T_START));
if T_FAILED > 0
    error('test_examples: %d example(s) failed.', T_FAILED);
end
