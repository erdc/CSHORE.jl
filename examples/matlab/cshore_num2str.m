function c = cshore_num2str(v)
%CSHORE_NUM2STR  Numbers as text for a .cshore file or a CSV, without loss.
%   c = cshore_num2str(v)   1-by-N cell array of char; NaN and Inf are written nan, inf, -inf.
v = double(v(:));
c = cell(1, numel(v));
for k = 1:numel(v)
    a = v(k);
    if isnan(a)
        s = 'nan';
    elseif isinf(a)
        if a > 0
            s = 'inf';
        else
            s = '-inf';
        end
    else
        s = sprintf('%.15g', a);
        if str2double(s) ~= a
            s = sprintf('%.17g', a);
        end
    end
    c{k} = s;
end
end
