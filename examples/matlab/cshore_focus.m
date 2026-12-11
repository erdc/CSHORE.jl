function [lo, hi] = cshore_focus(res)
%CSHORE_FOCUS  x-limits that show the part of the profile that changed.
%   [lo, hi] = cshore_focus(res)   (the whole profile when nothing moved)
x = res.x;
active = max(abs(res.dz), [], 1) > 0.02;
lo = x(1);
hi = x(end);
if any(active)
    a = x(find(active, 1, 'first'));
    b = x(find(active, 1, 'last'));
    w = max(b - a, 0.1 * (x(end) - x(1)));
    lo = max(x(1), a - 0.23 * w);
    hi = min(x(end), b + 0.23 * w);
end
end
