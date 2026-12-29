%% run_streaks.m — rolls lift up streaks in plane Couette flow, and the streaks break down
%  An example with our own start field: one pair of rolls, independent of x, plus a little random noise.
%      V = A (1-y^2)^2 cos(b z) ,   W = 4 A y (1-y^2) sin(b z)/b ,   b = 2 pi/Lz     (divergence free)
%  The rolls carry slow and fast fluid across the channel, which makes streaks in U. The streaks are
%  unstable to waves in x, and the noise is there to start these waves. Without noise (noise = 0) nothing
%  depends on x, and rolls and streaks decay in the end.
if ~exist('p','var'), p = struct(); end          % overrides, for batch runs
here = fileparts(mfilename('fullpath'));   addpath(fullfile(here,'..','src'))

%% Parameters  (edit these)
Re    = 400;
Lx    = 7*pi/4;    Lz = 6*pi/5;                 % box
Ny    = 35;        K  = 15;     M = 9;          % Chebyshev points, harmonics -K..K in z and 0..M in x
A     = 0.1;                                    % strength of the rolls
noise = 1e-2;      seed = 1;                    % size (L2 norm) and random seed of the noise
T     = 200;       dt = 0.04;   dtout = 1;      % length of the run, time step, time between saved fields
tshow = [0 0.15 0.5 1]*T;                       % times of the pictures
for f = fieldnames(p)', eval([f{1} ' = p.' f{1} ';']); end

%% Start field. cos(bz) = ( exp(ibz) + exp(-ibz) )/2, and W follows from dV/dy + dW/dz = 0
y = chebdif(Ny,1);   b = 2*pi/Lz;   u0 = noise*couette_random_start(Ny,K,M,Lx,Lz,1,seed);
v = A/2*(1-y.^2).^2;   dv = -2*A*y.*(1-y.^2);
for n = [-1 1]                                  % the harmonics n = -1 and 1 in z, m = 0 in x
    u0(:,K+1+n,2,1) = u0(:,K+1+n,2,1) + v;
    u0(:,K+1+n,3,1) = u0(:,K+1+n,3,1) + 1i*dv/(n*b);
end

%% Run
tic;   R = dns_couette(u0, 0:dtout:T, Lx, Lz, Re, dt);   toc

%% Energies (volume average of |u|^2/2) of the streaks, the rolls and everything that depends on x
[~,w] = clencurt(Ny-1);   w = w(:)/2;   nt = numel(R.t);   E = zeros(3,nt);   nz = [1:K K+2:2*K+1];
for i = 1:nt
    e = abs(R.u(:,:,:,:,i)).^2.*w/2;
    E(1,i) = sum(e(:,nz,1,1),'all');   E(2,i) = sum(e(:,nz,2:3,1),'all');   E(3,i) = 2*sum(e(:,:,:,2:end),'all');
end
[Emax,i] = max(E(1,:));   fprintf('  streaks are strongest at t = %g, energy %.4f\n', R.t(i), Emax);

%% Figure
figure('Name','rolls and streaks','Position',[60 100 1600 380]);   lt = {'Interpreter','latex'};
tiledlayout(1,numel(tshow)+1,'TileSpacing','compact','Padding','compact')
nexttile;   semilogy(R.t,max(E,1e-12),'LineWidth',2);   grid on;   xlabel('$t$',lt{:});   title('energy',lt{:});
legend('streaks','rolls','waves in $x$',lt{:},'Location','best');   set(gca,'FontSize',15,'FontName','times')
z = linspace(0,Lz,81);   ez = exp(1i*b*(-K:K).'*z);
for t1 = tshow
    [~,i] = min(abs(R.t-t1));   nexttile;   contourf(z,y,y+real(R.u(:,:,1,1,i)*ez),linspace(-1,1,21),'LineStyle','none');   caxis([-1 1])
    xlabel('$z$',lt{:});   ylabel('$y$',lt{:});   title(sprintf('$U(y,z)$, $t=%g$',R.t(i)),lt{:});   set(gca,'FontSize',15,'FontName','times')
end
if isfield(p,'png'), tmp = [tempname '.png'];   exportgraphics(gcf,tmp,'Resolution',200);   movefile(tmp,p.png); end
