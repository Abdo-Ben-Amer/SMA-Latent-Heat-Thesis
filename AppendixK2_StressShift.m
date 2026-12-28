function AppendixK2_StressShift()
%% ============================================================
%  AppendixK2_StressShift.m      (Appendix K of the thesis, Table K.2)
%  Gain of the latent-heat term when a bias stress moves the transformation
%  window upward (Clausius-Clapeyron effect, Section 6.8).
%
%  A_s and A_f are shifted by 0, 10, 20 and 30 degC, with Tset = A_f + 12 and
%  a 10 s reference. For each shift the pure wire of Appendix B is heated by
%    - FF-LHC (with the latent-heat term), and
%    - the same feed-forward law without that term,
%  and the simulated gain in time is compared with Equation (4.10).
%
%  Run : type AppendixK2_StressShift in MATLAB R2018a or later.
%        Nothing is saved to disk.
% ============================================================
d = 150e-6; Lw = 10e-3; Ac = pi*(d/2)^2;             % diameter (m), length (m), section (m^2)
p = struct('m',6450*Ac*Lw,'cp',837,'L',24000,'h',120,'Tamb',25,'e',0.3, ...
    'S',pi*d*Lw,'RA',1.00e-6*Lw/Ac,'RM',0.80e-6*Lw/Ac,'Ilimit',0.4,'aA',pi/10);
fprintf('shift (C) | sim gain (%%) | t_LHC (s) | t_conv (s) | I_peak (A) | closed form (%%)\n');
for shift = [0 10 20 30]
    p.As = 68+shift; p.Af = 78+shift;                % shifted window (degC)
    p.Tset = p.Af+12; p.rate = (p.Tset-p.Tamb)/10;   % target (degC) and rate (degC/s)
    [t1,I1] = heat_wire(p,1);                        % with the latent-heat term
    [t0,I0] = heat_wire(p,0);                        % without it
    fprintf('%9d | %12.1f | %9.3f | %10.3f | %10.3f | %15.1f\n', shift, 100*(1-t1/t0), t1, t0, ...
        max(I1,I0), 100*(p.L/p.cp)/((p.Af-p.Tamb)+p.L/p.cp));
end
end

function [t_Af,Ipk] = heat_wire(p,lat)
% Time to A_f and peak current; lat = 1 with, 0 without the latent term
opts  = odeset('RelTol',1e-8,'AbsTol',1e-8,'MaxStep',0.01);
[t,x] = ode45(@(t,x) wire_ode(x,p,lat), [0 45], [p.Tamb;1], opts);
i = find(x(:,1) >= p.Af,1,'first');
I = zeros(i,1);
for k = 1:i, [~,I(k)] = wire_ode(x(k,:),p,lat); end
t_Af = t(i); Ipk = max(I);
end

function [dx,I] = wire_ode(x,p,lat)
% Energy balance with the feed-forward current. State x = [T; xi].
T = x(1);
s = -0.5*p.aA*sin(p.aA*(T-p.As))*(T > p.As && T < p.Af);                                   % dxi/dT
Q = p.h*p.S*(T-p.Tamb) + p.e*5.670374419e-8*p.S*((T+273.15)^4-(p.Tamb+273.15)^4);         % losses (W)
R = p.RA + (p.RM-p.RA)*x(2);                                                               % resistance (ohm)
I = min(sqrt(max(0,p.m*(p.cp - lat*p.L*s)*p.rate*(T < p.Tset) + Q)/R), p.Ilimit);          % current (A)
dx = [1; s]*(I^2*R - Q)/(p.m*(p.cp - p.L*s));
end
