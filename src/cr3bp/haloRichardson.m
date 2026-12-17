function [s0, T, info] = haloRichardson(Az, mu, branch)

%HALORICHARDSON  Third-order analytical approximation of an L1 halo orbit.
%
%   [s0, T, info] = haloRichardson(Az, mu)
%   [s0, T, info] = haloRichardson(Az, mu, branch)
%
%   Az     : out-of-plane amplitude in Earth-Moon distance units
%            (e.g. 8000/384400 for 8000 km)
%   mu     : mass parameter m2/(m1+m2)
%   branch : 'N' (default) or 'S'. 'N' starts with z0 > 0 at the
%            Earth-side x-axis crossing, as the northern (N) branch of
%            the JPL periodic-orbit catalogue.
%
%   s0   : 6x1 initial state [x0 0 z0 0 vy0 0] in the rotating,
%          non-dimensional frame of cr3bpEOM (Earth at -mu, Moon at 1-mu),
%          taken at the crossing of the xz-plane on the Earth side of L1
%   T    : approximate period (non-dimensional time)
%   info : struct with gamma, the Legendre coefficients c2, c3, c4, the
%          linear frequency lambda, the in-plane amplitude Ax (Earth-Moon
%          units) and the frequency correction omega
%
%   Richardson's solution is written about L1 in units of gamma (distance
%   L1-Moon) and in the time tau = omega*t. It is converted to the frame of
%   cr3bpEOM with  x = xL1 + gamma*xR,  y = gamma*yR,  z = gamma*zR,
%   and velocities multiplied by gamma. The phase is taken as
%   lambda*tau + phi = 0, which puts the start on the xz-plane (y = 0)
%   with vx = vz = 0, the form used by haloCorrect.
%
%   Valid for L1 only (the L2 coefficients and frame differ). The result is
%   only an initial guess: it must be corrected with haloCorrect.
%
%   References:
%     D.L. Richardson, Analytic construction of periodic orbits about the
%       collinear points, Celestial Mechanics 22 (1980) 241-253:
%       Eq. (8a) c_n; Eq. (18) amplitude constraint; Eqs. (20a)-(20c)
%       third-order solution; Eq. (21) branch switch delta_n = 2 - n;
%       Appendix I coefficients (checked against Table I, Sun-Earth L1,
%       to 6 significant figures).

    if nargin < 3 || isempty(branch), branch = 'N'; end

    switch upper(branch)

        case 'N', dm =  1;                     % delta_n = 2 - n, n = 1
        case 'S', dm = -1;                     % n = 3

        otherwise
            error('haloRichardson:branch', 'branch must be ''N'' or ''S''')

    end

    % L1 position and gamma = distance from L1 to the Moon

    L     = lagrangePoints(mu);
    xL1   = L(1,1);
    gamma = 1 - mu - xL1;

    % Legendre coefficients c_n of the potential expanded about L1 (Eq. 8a)

    cn = @(n) (mu + (-1)^n*(1 - mu)*gamma^(n+1)/(1 - gamma)^(n+1)) / gamma^3;
    c2 = cn(2);  c3 = cn(3);  c4 = cn(4);

    % Linear in-plane frequency and amplitude ratio

    lam = sqrt((2 - c2 + sqrt(9*c2^2 - 8*c2))/2);
    k   = (lam^2 + 1 + 2*c2)/(2*lam);

    % Second-order coefficients (Appendix I)

    d1  = 3*lam^2/k*(k*(6*lam^2 - 1) - 2*lam);
    d2  = 8*lam^2/k*(k*(11*lam^2 - 1) - 2*lam);

    a21 =  3*c3*(k^2 - 2)/(4*(1 + 2*c2));
    a22 =  3*c3/(4*(1 + 2*c2));
    a23 = -3*c3*lam/(4*k*d1)*(3*k^3*lam - 6*k*(k - lam) + 4);
    a24 = -3*c3*lam/(4*k*d1)*(2 + 3*k*lam);
    b21 = -3*c3*lam/(2*d1)*(3*k*lam - 4);
    b22 =  3*c3*lam/d1;
    d21 = -c3/(2*lam^2);

    % Third-order coefficients (Appendix I)

    a31 = -9*lam/(4*d2)*(4*c3*(k*a23 - b21) + k*c4*(4 + k^2)) ...
          + (9*lam^2 + 1 - c2)/(2*d2)*(3*c3*(2*a23 - k*b21) + c4*(2 + 3*k^2));
    a32 = -1/d2*( 9*lam/4*(4*c3*(k*a24 - b22) + k*c4) ...
          + 3/2*(9*lam^2 + 1 - c2)*(c3*(k*b22 + d21 - 2*a24) - c4) );
    b31 =  3/(8*d2)*( 8*lam*(3*c3*(k*b21 - 2*a23) - c4*(2 + 3*k^2)) ...
          + (9*lam^2 + 1 + 2*c2)*(4*c3*(k*a23 - b21) + k*c4*(4 + k^2)) );
    b32 =  1/d2*( 9*lam*(c3*(k*b22 + d21 - 2*a24) - c4) ...
          + 3/8*(9*lam^2 + 1 + 2*c2)*(4*c3*(k*a24 - b22) + k*c4) );
    d31 =  3/(64*lam^2)*(4*c3*a24 + c4);
    d32 =  3/(64*lam^2)*(4*c3*(a23 - d21) + c4*(4 + k^2));

    % Frequency corrections and amplitude constraint (Eq. 18)

    den = 2*lam*(lam*(1 + k^2) - 2*k);
    s1  = ( 3/2*c3*(2*a21*(k^2 - 2) - a23*(k^2 + 2) - 2*k*b21) ...
          - 3/8*c4*(3*k^4 - 8*k^2 + 8) ) / den;
    s2  = ( 3/2*c3*(2*a22*(k^2 - 2) + a24*(k^2 + 2) + 2*k*b22 + 5*d21) ...
          + 3/8*c4*(12 - k^2) ) / den;
    l1  = -3/2*c3*(2*a21 + a23 + 5*d21) - 3/8*c4*(12 - k^2) + 2*lam^2*s1;
    l2  =  3/2*c3*(a24 - 2*a22) + 9/8*c4 + 2*lam^2*s2;
    Dlt = lam^2 - c2;

    % Amplitudes in Richardson's units (gamma) and frequency correction

    AzR = Az/gamma;
    AxR = sqrt(-(Dlt + l2*AzR^2)/l1);         % l1*Ax^2 + l2*Az^2 + Dlt = 0
    om  = 1 + s1*AxR^2 + s2*AzR^2;

    % State at tau1 = lambda*tau + phi = 0 (cos = 1, sin = 0), Eqs. (20a)-(20c)

    xR  = a21*AxR^2 + a22*AzR^2 - AxR + (a23*AxR^2 - a24*AzR^2) ...
          + (a31*AxR^3 - a32*AxR*AzR^2);
    zR  = dm*AzR + dm*d21*AxR*AzR*(1 - 3) + dm*(d32*AzR*AxR^2 - d31*AzR^3);
    vyR = lam*om*( k*AxR + 2*(b21*AxR^2 - b22*AzR^2) ...
          + 3*(b31*AxR^3 - b32*AxR*AzR^2) );

    s0 = [xL1 + gamma*xR; 0; gamma*zR; 0; gamma*vyR; 0];
    T  = 2*pi/(lam*om);

    info = struct('gamma', gamma, 'c2', c2, 'c3', c3, 'c4', c4, ...
                  'lambda', lam, 'k', k, 'Ax', gamma*AxR, 'Az', Az, ...
                  'omega', om);

end