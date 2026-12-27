function [V, info] = rgam_crb1path(theta, r, p, N0, G, alpha, W)
%RGAM_CRB1PATH  Full-Jacobian range bound of one path under compression,
%  with one combiner for all subcarriers or one combiner per subcarrier.
%
%  New file of task RGAM (author decision RESIDV-D1). No existing file of
%  this repository is changed. src/wb_crb_compressed.m takes one combiner
%  for all subcarriers; this function also takes one per subcarrier.
%
%  Equations: manuscript/paperC_sp.tex of paperC-lab, one path (d = 1).
%    eq:a_k             steering vector at subcarrier k
%    eq:Ry_k            covariance after the combiner
%    eq:da_derivs       derivatives of the steering vector
%    eq:dRy_domega to eq:dRy_dN0   derivatives of the covariance
%    eq:fim_k, eq:fim_wb           information, summed over subcarriers
%    eq:crb_r_fj        range bound, full Jacobian
%  The inverse is the diagonally equilibrated exact inverse, the same
%  operations as loc_inv_equilibrated in src/wb_crb_compressed.m.
%
%  The columns of W are replaced by an orthonormal basis Q of the same
%  column space (thin QR) before the covariance is formed. In exact
%  arithmetic this changes nothing: W = Q*S with S invertible, and
%  R, dR become S'*(.)*S, which leaves every trace of eq:fim_k as it is.
%  In floating point it keeps the condition number of W out of R.
%  No term is added to R (wb_crb_compressed adds 1e-12*eye(N_RF)).
%
%  Inputs
%    theta  path angle [rad]          r   path range [m]
%    p      path power                N0  noise variance
%    G      struct: M, N (snapshots), lambda_c [m], d_ant [m]
%    alpha  K x 1 frequency ratios f_k/f_c
%    W      M x n, or M x n x K (page k belongs to subcarrier k)
%  Outputs
%    V      range bound (variance) [m^2] of the K subcarriers together
%    info   J (4 x 4; omega, kappa, p, N0), cond_W (largest over the
%           pages), cond_eq (of the equilibrated J)
%
%  Never parsed or run by its writer (rule N6). 7-bit ASCII.
% =========================================================================

M     = size(W, 1);
n     = size(W, 2);
nPage = size(W, 3);
alpha = alpha(:);
K     = numel(alpha);
assert(M == G.M, 'rgam_crb1path: W has %d rows, G.M is %d.', M, G.M);
assert(n >= 2 && n <= M, 'rgam_crb1path: %d columns with M = %d.', n, M);
assert(nPage == 1 || nPage == K, ...
    'rgam_crb1path: %d combiners for %d subcarriers.', nPage, K);

mb  = (0:M-1).' - (M-1)/2;
mb2 = mb.^2;
q_scale = 2*pi*G.d_ant/G.lambda_c;
omega   = q_scale*cos(theta);
kappa   = pi*G.d_ant^2/G.lambda_c*sin(theta)^2/r;

J      = zeros(4, 4);
cond_W = 0;
Q      = [];
QQ     = [];
for k = 1:K
    if k <= nPage
        [Q, S] = qr(W(:,:,k), 0);
        cond_W = max(cond_W, cond(S));
        QQ = Q'*Q;                      % eq:dRy_dN0; the identity to rounding
    end
    J = J + loc_fim_k(omega, kappa, p, N0, alpha(k), mb, mb2, Q, QQ, G.N);
end

[C, cond_eq] = loc_inv_eq(J);
g_om = -2*r*cos(theta)/(q_scale*sin(theta)^2);
g_ka = -r/kappa;
V = g_om^2*C(1,1) + 2*g_om*g_ka*C(1,2) + g_ka^2*C(2,2);

info = struct('J', J, 'cond_W', cond_W, 'cond_eq', cond_eq);
end


function Jk = loc_fim_k(omega, kappa, p, N0, al, mb, mb2, Q, QQ, N)
% Information of one subcarrier: eq:fim_k with the matrices written out.
n    = size(Q, 2);
a    = exp(1j*al*omega*mb - 1j*al*kappa*mb2);
D    = Q'*[a, 1j*al*(mb.*a), -1j*al*(mb2.*a)];
d    = D(:,1);
d_om = D(:,2);
d_ka = D(:,3);
R    = p*(d*d') + N0*QQ;
R    = (R + R')/2;
dR1  = p*(d_om*d' + d*d_om');
dR2  = p*(d_ka*d' + d*d_ka');
dR3  = d*d';
T    = R \ [dR1, dR2, dR3, QQ];
T    = reshape(T, n, n, 4);
Jk   = zeros(4, 4);
for i = 1:4
    for j = i:4
        v = N*real(sum(sum(T(:,:,i) .* T(:,:,j).')));
        Jk(i,j) = v;
        Jk(j,i) = v;
    end
end
end


function [J_inv, cond_eq] = loc_inv_eq(J)
% Diagonally equilibrated exact inverse, J = D*Jn*D.
dj = sqrt(diag(J));
assert(all(isfinite(dj)) && all(dj > 0), ...
    'rgam_crb1path: information matrix with a non-positive diagonal entry.');
Dinv    = diag(1 ./ dj);
Jn      = Dinv*J*Dinv;
Jn      = (Jn + Jn.')/2;
cond_eq = cond(Jn);
J_inv   = Dinv*(Jn \ eye(4))*Dinv;
end
