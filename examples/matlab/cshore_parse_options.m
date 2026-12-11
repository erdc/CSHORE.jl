function opt = cshore_parse_options(opt, args, who)
%CSHORE_PARSE_OPTIONS  Put 'name', value pairs into a struct of defaults.
%   opt = cshore_parse_options(defaults, varargin, 'function name')
if mod(numel(args), 2) ~= 0
    error('cshore:input', '%s: options come in ''name'', value pairs.', who);
end
for k = 1:2:numel(args)
    if ~ischar(args{k}) || ~isfield(opt, args{k})
        error('cshore:input', '%s: unknown option. Options: %s.', who, strjoin(fieldnames(opt).', ', '));
    end
    opt.(args{k}) = args{k + 1};
end
end
