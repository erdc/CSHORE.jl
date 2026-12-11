function [julia, repo] = cshore_find_julia(julia, repo)
%CSHORE_FIND_JULIA  Locate the julia program and the CSHORE repository.
%   [julia, repo] = cshore_find_julia(julia, repo)   ('' or left out = search)
%   Julia: the argument, then the environment variable CSHORE_JULIA, then the usual
%   install places, then the PATH.
%   Repository (the folder with the model's Project.toml): the argument, then
%   CSHORE_REPO, then two folders above this file.
if nargin < 1, julia = ''; end
if nargin < 2, repo = ''; end
here = fileparts(mfilename('fullpath'));

if isempty(julia)
    julia = getenv('CSHORE_JULIA');
end
if ~isempty(julia)
    if exist(julia, 'file') ~= 2
        error('cshore:setup', ['Julia: no such file: %s. Give the full path of the julia program ' ...
              '(in a terminal: which julia; on Windows: where julia).'], julia);
    end
else
    home = getenv('HOME');
    if ispc
        home = getenv('USERPROFILE');
        loc = getenv('LOCALAPPDATA');
        cands = {fullfile(home, '.juliaup', 'bin', 'julia.exe')};
        d = dir(fullfile(loc, 'Programs', 'Julia*'));
        for k = numel(d):-1:1
            cands{end + 1} = fullfile(loc, 'Programs', d(k).name, 'bin', 'julia.exe'); %#ok<AGROW>
        end
        cands{end + 1} = fullfile(loc, 'Microsoft', 'WindowsApps', 'julia.exe');
        finder = 'where julia';
    else
        cands = {fullfile(home, '.juliaup', 'bin', 'julia'), '/opt/homebrew/bin/julia', ...
                 '/usr/local/bin/julia', '/usr/bin/julia'};
        d = dir('/Applications/Julia-*.app');
        for k = numel(d):-1:1
            cands{end + 1} = fullfile('/Applications', d(k).name, 'Contents', 'Resources', 'julia', 'bin', 'julia'); %#ok<AGROW>
        end
        finder = 'which julia';
    end
    for k = 1:numel(cands)
        if exist(cands{k}, 'file') == 2
            julia = cands{k};
            break
        end
    end
    if isempty(julia)
        [status, out] = system(finder);
        lines = regexp(out, '[^\r\n]+', 'match');
        if status == 0 && ~isempty(lines) && exist(strtrim(lines{1}), 'file') == 2
            julia = strtrim(lines{1});
        end
    end
    if isempty(julia)
        error('cshore:setup', ['Julia was not found. Install Julia 1.10 or newer (https://julialang.org/downloads), ' ...
              'then tell MATLAB where it is: setenv(''CSHORE_JULIA'', ''/full/path/to/julia''), or pass ' ...
              '''julia'', ''/full/path/to/julia'' to cshore_run. MATLAB started from the Dock or the Start menu ' ...
              'does not see the PATH of a terminal.']);
    end
end

given = ~isempty(repo) || ~isempty(getenv('CSHORE_REPO'));
if isempty(repo)
    repo = getenv('CSHORE_REPO');
end
if isempty(repo)
    repo = fileparts(fileparts(here));
end
toml = fullfile(repo, 'Project.toml');
if exist(toml, 'file') ~= 2 || isempty(regexp(fileread(toml), 'name\s*=\s*"CSHORE"', 'once'))
    if given
        error('cshore:setup', '%s is not the CSHORE repository (no Project.toml naming CSHORE there).', repo);
    end
    error('cshore:setup', ['The CSHORE repository was not found at %s. Tell MATLAB where the folder with the ' ...
          'model''s Project.toml is: setenv(''CSHORE_REPO'', ''/path/to/CSHORE''), or pass ''repo'', ''...''.'], repo);
end
end
