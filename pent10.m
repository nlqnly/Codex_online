function y = pent10(x, p)
% pent10  Single-segment ODE used repeatedly in msbvp construction.
% x is 13-dimensional for one segment.

global a b k01 k02 ar pentSegLengths pentNumSeg

% Determine segment type from seed curvature kx at left endpoint is not
% available here, so use current natural curvature heuristic:
% if the current state is initialized with kx near k02, it is a corner.
% For msbvp usage we keep one shared ODE and let the initial data + BCs
% distinguish segments; straight/corner difference here is conservative.

F1=x(1,:); F2=x(2,:); F3=x(3,:);
kx=x(4,:); ky=x(5,:); kz=x(6,:);
q0=x(10,:); q1=x(11,:); q2=x(12,:); q3=x(13,:);

% Heuristic segment type from initial/continuing kx proximity.
if abs(mean(kx)-k02) < abs(mean(kx)-k01)
  k0 = k02;
  L  = pentSegLengths(2);
else
  k0 = k01;
  L  = pentSegLengths(1);
end

y = zeros(13,size(x,2));
y(1,:) = F2.*kz - F3.*ky;
y(2,:) = F3.*kx - F1.*kz;
y(3,:) = F1.*ky - F2.*kx;
y(4,:) = 1/a*F2 + (b/a-1/a)*ky.*kz - (b*2*pi*p/ar).*kz/a;
y(5,:) = -1/b*F1 - (a/b-1/b)*kx.*kz + k0*a/b*kz;
y(6,:) = (a-b)*kx.*ky - k0*a*ky + (b*2*pi*p/ar).*kx;
y(7,:)  = 2*(q1.*q3 + q0.*q2);
y(8,:)  = 2*(q2.*q3 - q0.*q1);
y(9,:)  = 2*(q0.^2 + q3.^2 - 1/2);
y(10,:) = 1/2*(-q1.*kx - q2.*ky - q3.*kz);
y(11,:) = 1/2*( q0.*kx - q3.*ky + q2.*kz);
y(12,:) = 1/2*( q3.*kx + q0.*ky - q1.*kz);
y(13,:) = 1/2*(-q2.*kx + q1.*ky + q0.*kz);
y = y*L;
end
