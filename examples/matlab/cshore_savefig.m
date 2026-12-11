function file = cshore_savefig(fig, file)
%CSHORE_SAVEFIG  Save a figure as a PNG; close it when figures are not shown.
%   file = cshore_savefig(fig, 'figures/name.png')
folder = fileparts(file);
if ~isempty(folder) && exist(folder, 'dir') ~= 7
    mkdir(folder);
end
print(fig, file, '-dpng', '-r150');
fprintf('  figure: %s\n', file);
if strcmp(get(fig, 'Visible'), 'off')
    close(fig);
end
end
