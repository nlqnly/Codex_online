function y = pent(x, p)
% pent  ODE for a 5-sided ring: [straight, corner] repeated 5 times.
%
% Uses the same Cosserat-rod style equations as square.m but generalized
% to 10 segments. Segment scaling alternates between l1 (straight) and
% l2 (corner). Rest curvature uses k01 for straight and k02 for corner.
%
% State per segment: [F1 F2 F3 k1 k2 k3 r1 r2 r3 q0 q1 q2 q3]

global a b k01 k02 l1 l2 ar eta

nSeg = 10;
y = zeros(13*nSeg, size(x,2));

for s = 1:nSeg
  base = (s-1)*13;
  xs = x(base+(1:13),:);

  F1=xs(1,:); F2=xs(2,:); F3=xs(3,:);
  kx=xs(4,:); ky=xs(5,:); kz=xs(6,:);
  r1=xs(7,:); r2=xs(8,:); r3=xs(9,:);
  q0=xs(10,:); q1=xs(11,:); q2=xs(12,:); q3=xs(13,:);

  % choose segment type
  isCorner = mod(s,2)==0;
  if isCorner
    k0 = k02;
    L  = l2;
  else
    k0 = k01;
    L  = l1;
  end

  ys = zeros(13,size(x,2));

  ys(1,:) = F2.*kz - F3.*ky;
  ys(2,:) = F3.*kx - F1.*kz;
  ys(3,:) = F1.*ky - F2.*kx;

  ys(4,:) = 1/a*F2 + (b/a-1/a)*ky.*kz - (b*2*pi*p/ar).*kz/a;
  ys(5,:) = -1/b*F1 - (a/b-1/b)*kx.*kz + k0*a/b*kz;
  ys(6,:) = (a-b)*kx.*ky - k0*a*ky + (b*2*pi*p/ar).*kx;

  ys(7,:)  = 2*(q1.*q3 + q0.*q2);
  ys(8,:)  = 2*(q2.*q3 - q0.*q1);
  ys(9,:)  = 2*(q0.^2 + q3.^2 - 1/2);
  ys(10,:) = 1/2*(-q1.*kx - q2.*ky - q3.*kz);
  ys(11,:) = 1/2*( q0.*kx - q3.*ky + q2.*kz);
  ys(12,:) = 1/2*( q3.*kx + q0.*ky - q1.*kz);
  ys(13,:) = 1/2*(-q2.*kx + q1.*ky + q0.*kz);

  % symmetry breaking (optional): apply only to the last straight segment
  if (~isCorner) && (s==nSeg-1)
    L = eta*L;
  end

  y(base+(1:13),:) = ys * L;
end

end
