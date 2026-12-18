function [M, lam, nu] = monodromyMatrix(s0, T, mu)

%MONODROMYMATRIX  Monodromy matrix and stability indices of a periodic orbit.
%
%   [M, lam, nu] = monodromyMatrix(s0, T, mu)
%
%   s0  : 6x1 initial state of a periodic orbit (e.g. from haloCorrect)
%   T   : period of the orbit
%   mu  : mass parameter m2/(m1+m2)
%
%   M   : monodromy matrix, M = Phi(T, 0) (6x6)
%   lam : its six eigenvalues, sorted by decreasing modulus
%   nu  : stability indices [nu1 nu2], nu = (lambda + 1/lambda)/2
%
%   The eigenvalues of M come in pairs (lambda, 1/lambda). One pair is
%   always (1, 1) (direction along the orbit and along the family).
%   The other two pairs give the stability indices:
%     nu1 from the largest eigenvalue (unstable/stable pair)
%     nu2 from trace(M) = 2 + 2*nu1 + 2*nu2
%   |nu| > 1 : unstable pair,  |nu| <= 1 : centre (oscillatory) pair.
%   nu2 = +1 marks a bifurcation of the family.
%
%   References:
%     Koon, Lo, Marsden & Ross, Dynamical Systems, the Three-Body Problem
%       and Space Mission Design, 2nd ed., 2022, Sec. 4.3.
%     T.A. Grebow, Generating Periodic Orbits in the Circular Restricted
%       Three-Body Problem with Applications to Lunar South Pole Coverage,
%       MSc thesis, Purdue University, 2006, Sec. 3.2.3.

    opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    w0   = [s0(:); reshape(eye(6), 36, 1)];

    [~, w] = ode113(@(t,w) cr3bpEOMstm(t, w, mu), [0 T], w0, opts);
    M = reshape(w(end, 7:42), 6, 6);            % Phi after one full period

    lam = eig(M);
    [~, idx] = sort(abs(lam), 'descend');
    lam = lam(idx);

    nu1 = real(lam(1) + 1/lam(1))/2;            % unstable pair
    nu2 = (trace(M) - 2)/2 - nu1;               % second pair, from the trace
    nu  = [nu1 nu2];

end