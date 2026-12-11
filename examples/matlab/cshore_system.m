function [status, out, seconds] = cshore_system(cmd, echo)
%CSHORE_SYSTEM  Run a command for Julia and return its exit status and output.
%   [status, out, seconds] = cshore_system(cmd, echo)
%   On macOS and Linux LD_LIBRARY_PATH / DYLD_LIBRARY_PATH are emptied for the call and put
%   back afterwards: with MATLAB's libraries first Julia can load the wrong ones.
names = {'LD_LIBRARY_PATH', 'DYLD_LIBRARY_PATH'};
old = {getenv(names{1}), getenv(names{2})};
if ~ispc
    setenv(names{1}, '');
    setenv(names{2}, '');
end
t0 = tic;
try
    if echo
        [status, out] = system(cmd, '-echo');
    else
        [status, out] = system(cmd);
    end
catch err
    status = 1;
    out = err.message;
end
seconds = toc(t0);
if ~ispc
    setenv(names{1}, old{1});
    setenv(names{2}, old{2});
end
end
