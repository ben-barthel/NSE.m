function s = couette_stats(u, Lx, Lz)
% COUETTE_STATS  Numbers of a field (coefficients as in dns_couette.m) as in Channelflow's energy.asc:
%   s = [bulk u; bulk w; wall shear at y=-1; at y=+1; L2 norm; dissipation], of the
%   deviation from the laminar flow. As in Channelflow (diffops.cpp) the wall shear of one wall is HALF the
%   slope of the plane average (the length of the vector (dU/dy,dW/dy), here with the sign of dU/dy), so the sum
%   of both is the mean slope. Norm and dissipation are volume averages, dissipation = average of |curl u|^2.
if nargin < 2, Lx = 7*pi/4;  Lz = 6*pi/5; end
[Ny,nz,~,nx] = size(u);   K = (nz-1)/2;   [~,DM] = chebdif(Ny,1);   [~,w] = clencurt(Ny-1);   w = w(:)/2;
U = real(u(:,K+1,1,1));   W = real(u(:,K+1,3,1));   dU = DM*U;   dW = DM*W;   ws = @(j) sign(dU(j))*norm([dU(j) dW(j)])/2;   dbl = reshape([1 2*ones(1,nx-1)],1,1,1,[]);
ikx = 1i*2*pi/Lx*reshape(0:nx-1,1,1,1,[]);   ikz = 1i*2*pi/Lz*(-K:K);   dy = pagemtimes(DM,u);
om = cat(3, dy(:,:,3,:)-ikz.*u(:,:,2,:), ikz.*u(:,:,1,:)-ikx.*u(:,:,3,:), ikx.*u(:,:,2,:)-dy(:,:,1,:));
av = @(f) sum(abs(f).^2.*w.*dbl,'all');
s = [w.'*U; w.'*W; ws(Ny); ws(1); sqrt(av(u)); av(om)];
end
