%% run_transient_growth.m — the disturbance of laminar Couette flow which grows the most, small and large
%  Laminar Couette flow is linearly stable, but small disturbances can grow a lot before they decay.
%  1. linear problem: q_t = L q for one harmonic (kx,kz). The best start for the time Topt comes from the
%     singular value decomposition of exp(L Topt), in the energy norm
%  2. the DNS from this start, with several amplitudes. A small one follows the linear growth, a large
%     one changes the mean flow and grows less
%  Default: Re = 1000, kx = 0.035, kz = 1.6, Topt = 117. Published: 1184.6 (Butler & Farrell 1992).
if ~exist('p','var'), p = struct(); end          % overrides, for batch runs
here = fileparts(mfilename('fullpath'));   addpath(fullfile(here,'..','src'))

%% Parameters  (edit these)
Re   = 1000;
kx   = 0.035;      kz = 1.6;                    % wavenumbers of the disturbance, kx > 0
Topt = 117;                                     % time at which the growth is largest
amps = [1e-6 3e-3 1e-2];                        % amplitudes: L2 norm (volume average) of the start
T    = 240;        dt = 0.1;    dtout = 4;      % length of the run, time step, time between saved fields
Ny   = 49;         K  = 6;      M = 4;          % Chebyshev points, harmonics of kz and kx
for f = fieldnames(p)', eval([f{1} ' = p.' f{1} ';']); end

%% 1. The linear problem, q = [v; eta]
in = 2:Ny-1;   I = eye(Ny-2);   O = 0*I;   k2 = kx^2+kz^2;
[y,DM] = chebdif(Ny,2);   [~,D4] = cheb4c(Ny);   D1 = DM(in,in,1);   D2 = DM(in,in,2);   Y = diag(y(in));
Del = D2-k2*I;
L = [Del\((D4-2*k2*D2+k2^2*I)/Re - 1i*kx*Y*Del), O;  -1i*kz*I, Del/Re-1i*kx*Y];     % Orr-Sommerfeld and Squire, U = y
C = [1i*kx*D1, -1i*kz*I;  k2*I, O;  1i*kz*D1, 1i*kx*I]/k2;                           % q -> u, v, w
[~,w] = clencurt(Ny-1);   Q = C'*kron(eye(3),diag(w(in)))*C;   F = chol((Q+Q')/2);     % energy = |F q|^2
[~,S,V] = svd(F*expm(L*Topt)/F);   q0 = F\V(:,1);
tl = linspace(0,T,121);   Gl = zeros(size(tl));
for i = 1:numel(tl), Gl(i) = norm(F*expm(L*tl(i))*q0)^2; end
fprintf('  linear: energy grows by %.2f at t = %g\n', S(1)^2, Topt);

%% 2. The DNS
u1 = zeros(Ny,2*K+1,3,M+1);   u1(in,K+2,:,2) = reshape(C*q0,Ny-2,1,3);                 % harmonics n = 1, m = 1
en = @(u) sum(w(:)/2.*(sum(abs(u(:,:,:,1)).^2,[2 3]) + 2*sum(abs(u(:,:,:,2:end)).^2,[2 3 4])));   % volume average of |u|^2
G = zeros(numel(amps),numel(0:dtout:T));
for j = 1:numel(amps)
    u0 = u1*amps(j)/sqrt(en(u1));   R = dns_couette(u0, 0:dtout:T, 2*pi/kx, 2*pi/kz, Re, dt);
    for i = 1:numel(R.t), G(j,i) = en(R.u(:,:,:,:,i))/amps(j)^2; end
    fprintf('  DNS, amplitude %.0e: largest growth %.2f\n', amps(j), max(G(j,:)));
end

%% Figure
figure('Name','transient growth','Position',[80 200 700 450]);   lt = {'Interpreter','latex'};
plot(tl,Gl,'k','LineWidth',2.5);   hold on;   mk = {'bo','r--','m-.','g-','c-'};   nm = {'linear problem'};
for j = 1:numel(amps), plot(R.t,G(j,:),mk{mod(j-1,5)+1},'LineWidth',1.8);   nm{j+1} = sprintf('DNS, amplitude %.0e',amps(j)); end
hold off;   grid on;   xlabel('$t$',lt{:});   ylabel('$E(t)/E(0)$',lt{:});   legend(nm,'Location','best');   set(gca,'FontSize',15,'FontName','times')
if isfield(p,'png'), tmp = [tempname '.png'];   exportgraphics(gcf,tmp,'Resolution',200);   movefile(tmp,p.png); end
