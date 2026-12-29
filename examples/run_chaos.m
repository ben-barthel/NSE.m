%% run_chaos.m — two turbulent runs which start almost at the same point
%  Run 1 starts from a turbulent field, run 2 from the same field plus a disturbance of size del. In a chaotic
%  flow the difference grows on average exponentially, until the two fields have nothing to do with each other.
%  It also shows how to start a run from the last field of another one:  u0 = R.u(:,:,:,:,end)
if ~exist('p','var'), p = struct(); end          % overrides, for batch runs
here = fileparts(mfilename('fullpath'));   addpath(fullfile(here,'..','src'))

%% Parameters  (edit these)
Re   = 400;
Lx   = 7*pi/4;     Lz = 6*pi/5;                 % box
Ny   = 35;         K  = 15;     M = 9;          % Chebyshev points, harmonics -K..K in z and 0..M in x
T0   = 60;                                      % time from the random start to the turbulent field
T    = 200;                                     % length of the two runs
del  = 1e-4;                                    % L2 norm (volume average) of the difference at the start
dt   = 0.04;       dtout = 2;                   % time step, time between saved fields
amp  = 0.2;        seed = 1;                    % size and random seed of the start field
for f = fieldnames(p)', eval([f{1} ' = p.' f{1} ';']); end

%% Run
u0 = couette_random_start(Ny,K,M,Lx,Lz,amp,seed);
R  = dns_couette(u0, [0 T0], Lx, Lz, Re, dt);   ua = R.u(:,:,:,:,end);
ub = ua + couette_random_start(Ny,K,M,Lx,Lz,del,seed+100);
Ra = dns_couette(ua, 0:dtout:T, Lx, Lz, Re, dt);
Rb = dns_couette(ub, 0:dtout:T, Lx, Lz, Re, dt);

%% Size of the difference, and the dissipation of both runs
nt = numel(Ra.t);   d = zeros(1,nt);   D = zeros(2,nt);
for i = 1:nt
    s = couette_stats(Rb.u(:,:,:,:,i)-Ra.u(:,:,:,:,i),Lx,Lz);   d(i) = s(5);
    s = couette_stats(Ra.u(:,:,:,:,i),Lx,Lz);   D(1,i) = 1+s(6);
    s = couette_stats(Rb.u(:,:,:,:,i),Lx,Lz);   D(2,i) = 1+s(6);
end
fprintf('  the difference grows from %.1e to %.1e in %g time units\n', d(1), d(end), T);

%% Figure
figure('Name','two runs','Position',[80 200 1000 390]);   tiledlayout(1,2,'TileSpacing','compact');   lt = {'Interpreter','latex'};
nexttile;   semilogy(Ra.t,d,'b','LineWidth',2);   grid on;   xlabel('$t$',lt{:});   title('$\|\mathbf{u}_2-\mathbf{u}_1\|$',lt{:});   set(gca,'FontSize',15,'FontName','times')
nexttile;   plot(Ra.t,D(1,:),'k',Rb.t,D(2,:),'r--','LineWidth',2);   grid on;   xlabel('$t$',lt{:});   title('dissipation / laminar',lt{:})
legend('run 1','run 2',lt{:},'Location','best');   set(gca,'FontSize',15,'FontName','times')
if isfield(p,'png'), tmp = [tempname '.png'];   exportgraphics(gcf,tmp,'Resolution',200);   movefile(tmp,p.png); end
