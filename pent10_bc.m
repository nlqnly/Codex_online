function fbc = pent10_bc(data, T, x0, x1, p)
% pent10_bc  msbvp boundary conditions for 10 explicit segments.

nSeg = data.nSeg;
segN = data.segN;
k01 = data.k01;
k02 = data.k02;

fbc = [];

% Segment lengths fixed to 1 in local collocation coordinate
fbc = [fbc; T-1];

% Anchor first segment start to remove rigid body drift
fbc = [fbc;
  x0(7);
  x0(8);
  x0(9);
  x0(11);
  x0(12);
  x0(13)];

% Interface continuity: start of seg s+1 equals end of seg s
for s = 1:(nSeg-1)
  i0 = s*segN + (1:segN);
  i1 = (s-1)*segN + (1:segN);
  tmp = x0(i0) - x1(i1);
  if mod(s,2)==1
    tmp(4) = x0(i0(4)) - x1(i1(4)) + k01 - k02;
  else
    tmp(4) = x0(i0(4)) - x1(i1(4)) - k01 + k02;
  end
  fbc = [fbc; tmp(:)];
end

% Closure: start of seg1 equals end of seg10
closure = x0(1:segN) - x1((nSeg-1)*segN + (1:segN));
closure(4) = x0(4) - x1((nSeg-1)*segN + 4) - k01 + k02;
fbc = [fbc; closure(:)];
end
