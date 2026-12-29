function u0 = couette_random_start(Ny, K, M, Lx, Lz, amp, seed)
% COUETTE_RANDOM_START  Random smooth start field for dns_couette.m: divergence free, zero at the walls.
%   Random polynomials in y for v and eta of every harmonic, smaller for the higher harmonics. The plane
%   average is zero. amp is the L2 norm of the field (volume average, 0.2 makes the default box turbulent).
rs = RandStream('twister','Seed',seed);   [y,DM] = chebdif(Ny,1);   [~,w] = clencurt(Ny-1);
u0 = zeros(Ny,2*K+1,3,M+1);   np = 6;   T = cos(acos(y)*(0:np-1))./(1:np);
for m = 0:M
    for n = -K:K
        a = 2*pi/Lx*m;   b = 2*pi/Lz*n;   k2 = a^2+b^2;   if k2 == 0, continue; end
        c = exp(-0.7*(m+abs(n)))*complex(randn(rs,np,2),randn(rs,np,2));
        v = (1-y.^2).^2.*(T*c(:,1));   eta = (1-y.^2).*(T*c(:,2));   dv = DM*v;   dv([1 end]) = 0;
        u0(:,n+K+1,1,m+1) = (1i*a*dv-1i*b*eta)/k2;   u0(:,n+K+1,2,m+1) = v;   u0(:,n+K+1,3,m+1) = (1i*b*dv+1i*a*eta)/k2;
    end
end
u0(:,:,:,1) = (u0(:,:,:,1) + conj(u0(:,end:-1:1,:,1)))/2;                       % the field is real
dbl = reshape([1 2*ones(1,M)],1,1,1,[]);   u0 = u0*amp/sqrt(sum(abs(u0).^2.*w(:)/2.*dbl,'all'));
end
