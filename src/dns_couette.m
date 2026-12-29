function R = dns_couette(u0, t, Lx, Lz, Re, dt)
% DNS_COUETTE  Small direct numerical simulation of plane Couette flow. Walls at y = +-1 move
%   with +-1, no mean pressure gradient, periodic in x and z.
%
%   R = dns_couette(u0, t, Lx, Lz, Re, dt)
%
%   u0   Ny x (2K+1) x 3 x (M+1) Fourier coefficients of the deviation from the laminar flow U = y:
%          u = y e_x + sum u0(:,n,:,m) exp(i(kx x + kz z)) ,
%        n: harmonics -K ... K in z, m: harmonics 0 ... M in x (m < 0 are the complex conjugates),
%        third index: u, v, w. K and M must be at least 1. The coefficient m = 0, n = 0 is the plane-averaged profile
%   t    times at which we want the field, t(1) is the time of u0. The steps between them are
%        dt or a little less
%   R.u  Ny x (2K+1) x 3 x (M+1) x numel(t), and R.t, R.nstep
%
%   METHOD, wall-normal velocity v and vorticity eta, which removes the pressure. With N = (u.grad)u of the TOTAL velocity
%       v_t   = Lap^{-1} [ Lap^2 v/Re + k^2 Nv + d/dy( i kx Nu + i kz Nw ) ]
%       eta_t = Lap eta/Re - i kz Nu + i kx Nw
%   and for the plane average  U_t = U_yy/Re - Nu ,  W_t = W_yy/Re - Nw .
%   Each harmonic is  dq/dt = Lv q + G N .  Lv is integrated exactly with expm, and N with the
%   two-stage exponential Runge-Kutta scheme (second order):
%       a  = E q + dt phi1 G N(q)                      E = expm(Lv dt)
%       q1 = a   + dt phi2 G ( N(a) - N(q) )           phi1 = int_0^1 expm(Lv dt (1-s)) ds ,
%                                                      phi2 = the same integral with s ds
%   The products in N use 3/2 as many points in x and z, so there is no aliasing in x and z.
[Ny,nz,~,nx] = size(u0);   t = t(:);   K = (nz-1)/2;   M = nx-1;   Nyi = Ny-2;   in = 2:Ny-1;
kx = 2*pi/Lx*(0:M);   kz = 2*pi/Lz*(-K:K);   nk = nz*nx;   I = eye(Nyi);   O = zeros(Nyi);
[y,DM] = chebdif(Ny,2);   [~,D4] = cheb4c(Ny);   D1 = DM(in,in,1);   D2 = DM(in,in,2);
step = max(diff(t))/ceil(max(diff(t))/dt - 1e-9);
if any(abs(diff(t)/step - round(diff(t)/step)) > 1e-6), error('dns_couette: t must be uniform'); end

% ---- 1. matrices of every harmonic. C: q -> u,v,w
C = zeros(3*Nyi,2*Nyi,nk);   E = zeros(2*Nyi,2*Nyi,nk);   P1 = zeros(2*Nyi,3*Nyi,nk);   P2 = P1;
q = zeros(2*Nyi,1,nk);       uin = reshape(permute(u0(in,:,:,:),[1 3 2 4]),3*Nyi,1,nk);
for j = 1:nk
    [n,m] = ind2sub([nz nx],j);   a = kx(m);   b = kz(n);   k2 = a^2+b^2;
    if k2 == 0                                              % plane average: q = [U; W]
        Lv = blkdiag(D2,D2)/Re;   G = [-I O O; O O -I];   C(:,:,j) = [I O; O O; O I];
        toq = [I O O; O O I];
    else                                                    % q = [v; eta]
        Del = D2 - k2*I;   Del2 = D4 - 2*k2*D2 + k2^2*I;
        Lv = blkdiag(Del\Del2, Del)/Re;
        G  = [Del\(1i*a*D1), Del\(k2*I), Del\(1i*b*D1);  -1i*b*I, O, 1i*a*I];
        C(:,:,j) = [1i*a*D1, -1i*b*I;  k2*I, O;  1i*b*D1, 1i*a*I]/k2;
        toq = [O I O; 1i*b*I O -1i*a*I];                    % eta = u_z - w_x
    end
    n2 = 2*Nyi;   Z = zeros(n2);
    X = expm([Lv*step, eye(n2), Z; Z, Z, eye(n2); Z, Z, Z]);   % E, phi1 and phi2 in the first row
    E(:,:,j) = X(1:n2,1:n2);   P1(:,:,j) = step*X(1:n2,n2+1:2*n2)*G;   P2(:,:,j) = step*X(1:n2,2*n2+1:3*n2)*G;
    q(:,1,j) = toq*uin(:,1,j);
end

% ---- 2. time loop
mz = 3*(K+1);   mx = 3*(M+1);   iz = mod(-K:K,mz)+1;   ix = 1:nx;       % grid of the products
ikx = 1i*reshape(kx,1,1,[]);   ikz = 1i*kz;   dbl = [1 2*ones(1,M)];    % u = Re sum dbl*(...)
R.t = t;   R.u = zeros([size(u0) numel(t)]);   R.u(:,:,:,:,1) = keep(q);   R.nstep = 0;
for i = 2:numel(t)
    for s = 1:round((t(i)-t(i-1))/step)
        N0 = nonlin(q);
        a1 = pagemtimes(E,q) + pagemtimes(P1,N0);
        q  = a1 + pagemtimes(P2, nonlin(a1)-N0);   R.nstep = R.nstep+1;
    end
    if ~all(isfinite(q(:))), error('dns_couette: blew up before t = %g, take a smaller dt',t(i)); end
    R.u(:,:,:,:,i) = keep(q);
end

    function f = keep(q)                                    % velocities on all points, with the walls
        f = zeros(size(u0));   f(in,:,:,:) = permute(reshape(pagemtimes(C,q),Nyi,3,nz,nx),[1 3 2 4]);
    end
    function N = nonlin(q)                                  % (u.grad)u of the total velocity
        c = permute(reshape(pagemtimes(C,q),Nyi,3,nz,nx),[1 3 4 2]);      % y, kz, kx, component
        g = cell(1,3);                                      % velocities and derivatives on the grid
        N = zeros(Nyi,3,nz,nx);
        for e = 1:3, g{e} = grid(c(:,:,:,e)); end
        g{1} = g{1} + y(in);
        for e = 1:3
            h = g{1}.*grid(ikx.*c(:,:,:,e)) + g{3}.*grid(ikz.*c(:,:,:,e)) + ...
                g{2}.*(grid(reshape(D1*reshape(c(:,:,:,e),Nyi,[]),Nyi,nz,nx)) + (e==1));   % dy/dy = 1
            h = fft(fft(h,[],2),[],3)/(mz*mx);   N(:,e,:,:) = h(:,iz,ix);
        end
        N = reshape(N,3*Nyi,1,nk);
    end
    function f = grid(c)                                    % harmonics -> points in x and z
        A = zeros(Nyi,mz,mx);   A(:,iz,ix) = c.*reshape(dbl,1,1,[]);
        f = real(ifft(ifft(A,[],2),[],3))*mz*mx;
    end
end
