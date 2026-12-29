%% validate_couette.m — checks of dns_couette.m against exact and published results. A few minutes.
%  1  the laminar flow stays laminar
%  2  a plane-averaged profile sin(pi y) decays like exp(-pi^2 t/Re), exact
%  3  transient growth of a small disturbance: G = 1184.6 at Re = 1000, kx = 0.035, kz = 1.6
%     (Butler & Farrell 1992, Trefethen et al. 1993)
%  4  energy balance of a turbulent field: d/dt E = production - dissipation
%  5  second order in the time step,   6  divergence
clear;  addpath(fullfile(fileparts(mfilename('fullpath')),'..','src'))
Re = 400;  Lx = 7*pi/4;  Lz = 6*pi/5;   nm = @(u) max(abs(u(:)));
u0 = zeros(35,5,3,3);   R = dns_couette(u0,[0 5],Lx,Lz,Re,0.05);
fprintf('1  laminar flow: largest deviation %.1e\n', nm(R.u));

y = chebdif(35,1);   u0(:,3,1,1) = sin(pi*y);   R = dns_couette(u0,[0 20],Lx,Lz,Re,0.05);
fprintf('2  sin(pi y) decay: error %.1e\n', nm(R.u(:,:,:,:,2)-u0*exp(-pi^2*20/Re)));

%  3: the best disturbance from the matrix exponential of the linear problem, then the DNS with a small amplitude
N = 49;  Rb = 1000;  a = 0.035;  b = 1.6;  T = 117;  k2 = a^2+b^2;  in = 2:N-1;  I = eye(N-2);  O = 0*I;
[yb,DM] = chebdif(N,2);  [~,D4] = cheb4c(N);  D1 = DM(in,in,1);  D2 = DM(in,in,2);  Yd = diag(yb(in));
Del = D2-k2*I;   L = [Del\((D4-2*k2*D2+k2^2*I)/Rb - 1i*a*Yd*Del), O; -1i*b*I, Del/Rb-1i*a*Yd];
[~,w] = clencurt(N-1);   C = [1i*a*D1, -1i*b*I; k2*I, O; 1i*b*D1, 1i*a*I]/k2;   F = chol((C'*kron(eye(3),diag(w(in)))*C+(C'*kron(eye(3),diag(w(in)))*C)')/2);
[~,S,V] = svd(F*expm(L*T)/F);   q = C*(F\V(:,1));   u0 = zeros(N,3,3,2);   u0(in,3,:,2) = 1e-6*reshape(q,N-2,1,3);
e = @(u) sum(abs(u(:,3,:,2)).^2.*w(:),'all');
R = dns_couette(u0,[0 T],2*pi/a,2*pi/b,Rb,0.1);
fprintf('3  transient growth: DNS %.2f, matrix exponential %.2f, published 1184.6\n', e(R.u(:,:,:,:,2))/e(u0), S(1)^2);

%  4-6: a turbulent field
u0 = couette_random_start(35,15,9,Lx,Lz,0.2,1);   R = dns_couette(u0,[0 20],Lx,Lz,Re,0.04);   u1 = R.u(:,:,:,:,2);
R = dns_couette(u1,(0:4)*0.04,Lx,Lz,Re,0.01);   [~,w] = clencurt(34);   dbl = reshape([1 2*ones(1,9)],1,1,1,[]);
E = zeros(1,5);   for i = 1:5, s = couette_stats(R.u(:,:,:,:,i),Lx,Lz);   E(i) = s(5)^2/2; end
dE = (E(1)-8*E(2)+8*E(4)-E(5))/(12*0.04);   u = R.u(:,:,:,:,3);   s = couette_stats(u,Lx,Lz);
P = -real(sum(u(:,:,1,:).*conj(u(:,:,2,:)).*w(:)/2.*dbl,'all'));   diss = s(6)/Re;
fprintf('4  energy balance: dE/dt = %.6e, production - dissipation = %.6e (%.3e - %.3e)\n', dE, P-diss, P, diss);
U = cell(1,3);   for i = 1:3, R = dns_couette(u1,[0 4],Lx,Lz,Re,0.04/2^(i-1));   U{i} = R.u(:,:,:,:,2); end
fprintf('5  time step: change from dt = 0.04 to 0.02 %.1e, from 0.02 to 0.01 %.1e, ratio %.2f (second order: 4)\n', ...
    nm(U{1}-U{2}), nm(U{2}-U{3}), nm(U{1}-U{2})/nm(U{2}-U{3}));
[~,DM] = chebdif(35,1);   u = U{3};
d = 1i*2*pi/Lx*reshape(0:9,1,1,1,[]).*u(:,:,1,:) + pagemtimes(DM,u(:,:,2,:)) + 1i*2*pi/Lz*(-15:15).*u(:,:,3,:);
fprintf('6  divergence inside the channel %.1e, largest velocity gradient %.1f\n', nm(d(2:end-1,:,:,:)), nm(DM*reshape(u,35,[])));
