%% plot_validation.m — the checks of validate_couette.m as a figure, output/checks.png. A few minutes.
clear;  Re = 400;  Lx = 7*pi/4;  Lz = 6*pi/5;   here = fileparts(mfilename('fullpath'));   addpath(fullfile(here,'..','src'))

%  (a) decay of a plane-averaged sin(pi y), exact exp(-pi^2 t/Re)
y = chebdif(35,1);   u0 = zeros(35,5,3,3);   u0(:,3,1,1) = sin(pi*y);   ta = 0:5:100;
R = dns_couette(u0,ta,Lx,Lz,Re,0.05);   ea = squeeze(max(abs(real(R.u(:,3,1,1,:))),[],1))/max(abs(sin(pi*y)));

%  (b) transient growth at Re = 1000, kx = 0.035, kz = 1.6: optimal start for T = 117, matrix exponential and DNS
N = 49;  Rb = 1000;  a = 0.035;  b = 1.6;  T = 117;  k2 = a^2+b^2;  in = 2:N-1;  I = eye(N-2);  O = 0*I;
[yb,DM] = chebdif(N,2);  [~,D4] = cheb4c(N);  D1 = DM(in,in,1);  D2 = DM(in,in,2);  Yd = diag(yb(in));
Del = D2-k2*I;   L = [Del\((D4-2*k2*D2+k2^2*I)/Rb - 1i*a*Yd*Del), O; -1i*b*I, Del/Rb-1i*a*Yd];
[~,w] = clencurt(N-1);   C = [1i*a*D1, -1i*b*I; k2*I, O; 1i*b*D1, 1i*a*I]/k2;   Q = C'*kron(eye(3),diag(w(in)))*C;   F = chol((Q+Q')/2);
[~,~,V] = svd(F*expm(L*T)/F);   u0 = zeros(N,3,3,2);   u0(in,3,:,2) = 1e-6*reshape(C*(F\V(:,1)),N-2,1,3);
tb = 0:9:234;   R = dns_couette(u0,tb,2*pi/a,2*pi/b,Rb,0.1);
e = @(u) sum(abs(u(:,3,:,2)).^2.*w(:),'all');   Gd = arrayfun(@(i) e(R.u(:,:,:,:,i)),1:numel(tb))/e(u0);
tl = 0:3:234;   Gl = arrayfun(@(t) norm(F*expm(L*t)*(F\V(:,1)))^2, tl);

%  (c) energy balance of turbulent flow: d/dt E against production - dissipation
u0 = couette_random_start(35,15,9,Lx,Lz,0.2,1);   tc = 0:0.5:80;   R = dns_couette(u0,tc,Lx,Lz,Re,0.04);
[~,w] = clencurt(34);   dbl = reshape([1 2*ones(1,9)],1,1,1,[]);   E = 0*tc;   B = E;
for i = 1:numel(tc)
    u = R.u(:,:,:,:,i);   s = couette_stats(u,Lx,Lz);   E(i) = s(5)^2/2;
    B(i) = -real(sum(u(:,:,1,:).*conj(u(:,:,2,:)).*w(:)/2.*dbl,'all')) - s(6)/Re;
end
j = 3:numel(tc)-2;   dE = (E(j-2)-8*E(j-1)+8*E(j+1)-E(j+2))/(12*0.5);   u1 = R.u(:,:,:,:,41);        % the field at t = 20

%  (d) error of the time step, against dt = 0.0025
dts = [0.04 0.02 0.01 0.005];   R = dns_couette(u1,[0 4],Lx,Lz,Re,0.0025);   Ur = R.u(:,:,:,:,2);   ed = 0*dts;
for i = 1:4, R = dns_couette(u1,[0 4],Lx,Lz,Re,dts(i));   d = R.u(:,:,:,:,2)-Ur;   ed(i) = max(abs(d(:))); end
fprintf('(a) largest error %.1e\n(b) largest relative difference %.1e, at t = 117: %.2f\n(c) largest difference %.1e, largest |dE/dt| %.1e (t > 5)\n(d) errors %s\n', ...
    max(abs(ea.'-exp(-pi^2*ta/Re))), max(abs(Gd./interp1(tl,Gl,tb)-1)), Gd(tb==117), max(abs(dE(tc(j)>5)-B(j(tc(j)>5)))), max(abs(dE(tc(j)>5))), mat2str(ed,3));

figure('Name','checks of dns_couette.m','Position',[60 100 1700 400]);   tiledlayout(1,4,'TileSpacing','compact','Padding','compact');   lt = {'Interpreter','latex'};
nexttile;   plot(ta,exp(-pi^2*ta/Re),'k','LineWidth',2);   hold on;   plot(ta,ea,'bo','LineWidth',1.5);   title('(a) decay of $\sin(\pi y)$',lt{:});   xlabel('$t$',lt{:});   ylabel('amplitude',lt{:});   legend('exact','DNS',lt{:})
nexttile;   plot(tl,Gl,'k','LineWidth',2);   hold on;   plot(tb,Gd,'bo','LineWidth',1.5);   plot(117,1184.6,'rp','MarkerSize',14,'MarkerFaceColor','r');   title('(b) transient growth, $Re=1000$',lt{:});   xlabel('$t$',lt{:});   ylabel('$E(t)/E(0)$',lt{:});   legend('matrix exponential','DNS','published 1184.6',lt{:},'Location','south')
nexttile;   plot(tc(j),dE,'k','LineWidth',3);   hold on;   plot(tc,B,'b--','LineWidth',1.8);   xlim([5 80]);   title('(c) energy balance, turbulent',lt{:});   xlabel('$t$',lt{:});   legend('$dE/dt$','production $-$ dissipation',lt{:},'Location','best')
nexttile;   loglog(dts,ed,'bo-','LineWidth',1.5);   hold on;   loglog(dts,ed(1)*(dts/dts(1)).^2,'k--','LineWidth',1.5);   title('(d) error after 4 time units',lt{:});   xlabel('$dt$',lt{:});   legend('DNS','second order',lt{:},'Location','northwest')
xlim([0.004 0.05]);   xticks(fliplr(dts))
for ax = findobj(gcf,'Type','axes').', set(ax,'FontSize',15,'FontName','times');  grid(ax,'on'); end
if ~exist(fullfile(here,'output'),'dir'), mkdir(fullfile(here,'output')); end
tmp = [tempname '.png'];   exportgraphics(gcf,tmp,'Resolution',200);   movefile(tmp,fullfile(here,'output','checks.png'));
