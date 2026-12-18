function [s0, T, hist] = haloCorrect(s0, T, mu, tol, maxIter)

%HALOCORRECT  L1/L2 halo orbit by differential correction (z0 fixed).
%
%   [s0, T, hist] = haloCorrect(s0, T, mu, tol, maxIter)
%
%   s0      : initial guess [x0 0 z0 0 vy0 0] on the xz-plane (y = 0),
%             e.g. from haloRichardson
%   T       : guess of the period (only used to size the integration span)
%   mu      : mass parameter m2/(m1+m2)
%   tol     : tolerance on |vx| and |vz| at the half-period crossing
%             (default 1e-11)
%   maxIter : maximum number of iterations (default 20)
%
%   s0      : corrected initial state (z0 unchanged)
%   T       : period (twice the half-period crossing time)
%   hist    : one row per iteration [|vx1| |vz1| x0 vy0]
%
%   A halo orbit is symmetric about the xz-plane: if it crosses y = 0
%   perpendicularly (vx = vz = 0) at t = 0 and again at T/2, it closes.
%   The method integrates from s0 to the next y = 0 crossing and corrects
%   x0 and vy0 (z0 fixed) until vx1 = vz1 = 0 there. Because the crossing
%   time changes with the initial state, the STM is corrected with the
%   condition y(T/2) = 0:
%
%     [dvx1; dvz1] = ( Phi([4 6],[1 5]) - [ax1; az1]*Phi(2,[1 5])/vy1 ) * [dx0; dvy0]
%
%   References:
%     T.A. Grebow, Generating Periodic Orbits in the Circular Restricted
%       Three-Body Problem with Applications to Lunar South Pole Coverage,
%       MSc thesis, Purdue University, 2006, Sec. 3.2.1, Eq. (3.45).
%     Koon, Lo, Marsden & Ross, Dynamical Systems, the Three-Body Problem
%       and Space Mission Design, 2nd ed., 2022, Sec. 4.4.

    if nargin < 4, tol = 1e-11;
    
    end
    
    if nargin < 5, maxIter = 20;
    
    end

    s0   = s0(:);
    dir0 = -sign(s0(5));                        % next crossing: y moves back to 0
    opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-12, ...
                  'Events', @(t,w) xzPlaneCrossing(t, w, dir0));
    hist = nan(maxIter, 4);

    for k = 1:maxIter

        w0 = [s0; reshape(eye(6), 36, 1)];
        [~, ~, te, we] = ode113(@(t,w) cr3bpEOMstm(t, w, mu), [0 2*T], w0, opts);

        t1  = te(end);                          % half period
        s1  = we(end, 1:6).';                   % state at the crossing
        Phi = reshape(we(end, 7:42), 6, 6);     % STM at the crossing
        vx1 = s1(4);  vz1 = s1(6);  vy1 = s1(5);
        hist(k,:) = [abs(vx1) abs(vz1) s0(1) s0(5)];

        if max(abs([vx1 vz1])) < tol            % perpendicular crossing: done

            T = 2*t1;  hist = hist(1:k,:);  return

        end

        ds1 = cr3bpEOM(0, s1, mu);              % [.. ax1 ay1 az1] at the crossing
        J   = Phi([4 6],[1 5]) - ds1([4 6])*Phi(2,[1 5])/vy1;   % Grebow Eq. (3.45)
        d   = -J \ [vx1; vz1];                  % [dx0; dvy0]

        s0(1) = s0(1) + d(1);
        s0(5) = s0(5) + d(2);
        T     = 2*t1;

    end

    error('haloCorrect:noConvergence', 'No convergence in %d iterations', maxIter)

end

% ---------------------------------------------------------------------

function [val, isterminal, direction] = xzPlaneCrossing(~, w, dir0)

%XZPLANECROSSING  Event: y = 0 crossed in direction dir0 (half period).

    val        = w(2);
    isterminal = 1;                             % stop the integration there
    direction  = dir0;

end