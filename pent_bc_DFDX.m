function Jbc = pent_bc_DFDX(T, x0, x1, p)
% pent_bc_DFDX  Jacobian of pent_bc.
%
% This is a sparse, hand-assembled Jacobian for the boundary conditions.
% It matches the constraint structure in pent_bc.m.

nSeg = 10;
segN = 13;

% Count constraints:
% anchor (gauge): 7
% cont: (nSeg-1)*segN = 9*13 = 117
% closure: 13
m = 7 + (nSeg-1)*segN + segN;

% Variables:
% x0 has nSeg*segN, x1 has nSeg*segN => total 2*nSeg*segN
n = 2*nSeg*segN;

Jbc = zeros(m,n);
row = 0;

% --- anchor ---
% T-1
row=row+1; Jbc(row,1) = 1;
% Gauge: x0(7)=0, x0(8)=0, x0(9)=0, x0(11)=0, x0(12)=0, x0(13)=0
anchorIdx = [7 8 9 11 12 13];
for k=1:numel(anchorIdx)
  row=row+1;
  Jbc(row, 1+anchorIdx(k)) = 1; % x0 block starts at column 2 (after T)
end

% Helpers for column indexing
% Columns: [T, x0(1..130), x1(1..130)]
x0c = @(i) 1 + i;
x1c = @(i) 1 + nSeg*segN + i;

% --- cont ---
for s=1:(nSeg-1)
  i0 = (s*segN) + (1:segN);
  i1 = ((s-1)*segN) + (1:segN);

  for j=1:segN
    row=row+1;
    Jbc(row, x0c(i0(j))) = 1;
    Jbc(row, x1c(i1(j))) = -1;
  end

  % curvature-offset overrides happen on the row corresponding to j=4
  % That row is the (segN-4+1)th within this block.
  % We do not change Jacobian structure: still +1 on x0(k1) and -1 on x1(k1).
end

% --- closure ---
% x0(1:13) - x1(endBase+1:endBase+13)
endBase = (nSeg-1)*segN;
for j=1:segN
  row=row+1;
  Jbc(row, x0c(j)) = 1;
  Jbc(row, x1c(endBase+j)) = -1;
end

end
