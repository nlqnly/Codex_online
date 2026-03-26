function Jbc = pent10_bc_DFDX(data, T, x0, x1, p)
% pent10_bc_DFDX  Jacobian for pent10_bc in msbvp format.

nSeg = data.nSeg;
segN = data.segN;
nt = numel(T);
nx = numel(x0);
np = numel(p);

m = nt + 6 + (nSeg-1)*segN + segN;
Jbc = zeros(m, nt + 2*nx + np);
row = 0;

% T-1
for i = 1:nt
  row = row + 1;
  Jbc(row, i) = 1;
end

% anchor on first segment start
anchorIdx = [7 8 9 11 12 13];
for k = 1:numel(anchorIdx)
  row = row + 1;
  Jbc(row, nt + anchorIdx(k)) = 1;
end

% continuity rows
for s = 1:(nSeg-1)
  i0 = s*segN + (1:segN);
  i1 = (s-1)*segN + (1:segN);
  for j = 1:segN
    row = row + 1;
    Jbc(row, nt + i0(j)) = 1;
    Jbc(row, nt + nx + i1(j)) = -1;
  end
end

% closure rows
endBase = (nSeg-1)*segN;
for j = 1:segN
  row = row + 1;
  Jbc(row, nt + j) = 1;
  Jbc(row, nt + nx + endBase + j) = -1;
end
end
