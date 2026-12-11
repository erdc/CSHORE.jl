function [t, hrms, tp, swl] = example_storm(varargin)
%EXAMPLE_STORM  A storm that builds and decays as sin^2.
%   [t, hrms, tp, swl] = example_storm('name', value, ...)
%   Returns columns: time (s), Hrms (m), peak period (s), still-water level (m).
%   Options (defaults): 'hours' 18, 'step_h' 1, 'hrms_calm' 0.7, 'hrms_peak' 2.1,
%   'tp_calm' 7, 'tp_peak' 10, 'swl_calm' 0.3, 'surge_peak' 1.5.
p = struct('hours', 18, 'step_h', 1, 'hrms_calm', 0.7, 'hrms_peak', 2.1, 'tp_calm', 7, 'tp_peak', 10, ...
           'swl_calm', 0.3, 'surge_peak', 1.5);
p = cshore_parse_options(p, varargin, 'example_storm');
t = (0:p.step_h:p.hours).' * 3600;
s = sin(pi * t / t(end)) .^ 2;
hrms = p.hrms_calm + (p.hrms_peak - p.hrms_calm) * s;
tp = p.tp_calm + (p.tp_peak - p.tp_calm) * s;
swl = p.swl_calm + p.surge_peak * s;
end
