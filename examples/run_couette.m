%% run_couette.m — turbulent plane Couette flow with dns_couette.m
%  Walls at y = +-1 which move with +-1. Lengths in half-heights, time in h/U_wall.
%  The default is the small box of Hamilton, Kim & Waleffe (1995) at Re = 400: one pair of streaks
%  which grow, break down and form again. 26 ms per step on one core, 11 minutes per 1000 time units.
if ~exist('p','var'), p = struct(); end          % overrides, for batch runs
here = fileparts(mfilename('fullpath'));   addpath(fullfile(here,'..','src'))

%% Parameters  (edit these)
Re    = 400;
Lx    = 7*pi/4;    Lz = 6*pi/5;                 % box
Ny    = 35;        K  = 15;     M = 9;          % Chebyshev points, harmonics -K..K in z and 0..M in x
T     = 600;                                    % length of the run
dt    = 0.04;                                   % time step
dtout = 2;                                      % time between saved fields
amp   = 0.2;       seed = 1;                    % size and random seed of the start field
u0    = [];                                     % or your own start field, Ny x (2K+1) x 3 x (M+1)
savefile = fullfile(here,'output','couette.mat');   % '' saves nothing
for f = fieldnames(p)', eval([f{1} ' = p.' f{1} ';']); end

%% Run
if isempty(u0), u0 = couette_random_start(Ny,K,M,Lx,Lz,amp,seed); end
tic;   R = dns_couette(u0, 0:dtout:T, Lx, Lz, Re, dt);   toc
nt = numel(R.t);   s = zeros(6,nt);   for i = 1:nt, s(:,i) = couette_stats(R.u(:,:,:,:,i),Lx,Lz); end
wallstress = 1 + s(3,:)+s(4,:);   dissipation = 1 + s(6,:);        % both divided by the laminar value
k = R.t.' > min(200,T/2);   u = R.u;   y = chebdif(size(u0,1),1);   K = (size(u0,2)-1)/2;
fprintf('  mean over t > %g: wall stress %.3f, dissipation %.3f (laminar: 1)\n', min(200,T/2), mean(wallstress(k)), mean(dissipation(k)));
if ~isempty(savefile)                            % temporary file first, so a stopped run leaves no broken file
    if ~exist(fileparts(savefile),'dir'), mkdir(fileparts(savefile)); end
    t = R.t;   tmp = [tempname '.mat'];   save(tmp,'u','t','y','Re','Lx','Lz','dt','s','-v7.3');   movefile(tmp,savefile);
end

%% Figure: history, mean profile, and the streaks at the last time
figure('Name','plane Couette flow','Position',[80 200 1350 380]);   tiledlayout(1,3,'TileSpacing','compact');   lt = {'Interpreter','latex'};
nexttile;   plot(R.t,wallstress,'b',R.t,dissipation,'r--','LineWidth',1.5);   grid on;   xlabel('$t$',lt{:});
legend('wall stress','dissipation',lt{:},'Location','best');   title('divided by the laminar value',lt{:});   set(gca,'FontSize',15,'FontName','times')
nexttile;   plot(y+mean(real(u(:,K+1,1,1,k)),5),y,'b','LineWidth',2);   hold on;   plot(y,y,'k:','LineWidth',1.5);   hold off;   grid on
xlabel('$\overline{U}$',lt{:});   ylabel('$y$',lt{:});   legend('turbulent mean','laminar',lt{:},'Location','northwest');   set(gca,'FontSize',15,'FontName','times')
nexttile;   z = linspace(0,Lz,81);   U = y + real(u(:,:,1,1,end)*exp(1i*2*pi/Lz*(-K:K).'*z));
contourf(z,y,U,20,'LineStyle','none');   colorbar;   xlabel('$z$',lt{:});   ylabel('$y$',lt{:});
title(sprintf('$U(y,z)$, average in $x$, $t=%g$',R.t(end)),lt{:});   set(gca,'FontSize',15,'FontName','times')
if isfield(p,'png'), tmp = [tempname '.png'];   exportgraphics(gcf,tmp,'Resolution',200);   movefile(tmp,p.png); end
