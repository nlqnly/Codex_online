function fbc = pent_bc(T, x0, x1, p)
% pent_bc  Boundary conditions for 10-segment pentagon ring.
%
% Enforces:
%   - a small set of anchoring constraints to fix rigid-body freedoms
%   - continuity between consecutive segments
%   - closure: end of last segment equals start of first segment
%
% State per segment has 13 components.

global k01 k02

nSeg = 10;
segN = 13;

% Gauge / anchoring constraints
% Keep the initial configuration planar and remove rigid-body drift.
% 1) Enforce normalized independent variable:
% 2) Fix translation by pinning the starting position r(0) = 0.
% 3) Fix rotation by pinning the starting quaternion to identity direction
%    (q1=q2=q3=0). (q0 is then set by the solution / normalization.)
anchor = [
  T-1;
  x0(7)-0;
  x0(8)-0;
  x0(9)-0;
  x0(11)-0;
  x0(12)-0;
  x0(13)-0;
];

% Continuity constraints across internal interfaces:
% segment s+1 start equals segment s end.
cont = [];
for s = 1:(nSeg-1)
  i0 = (s*segN) + (1:segN);     % start indices of seg s+1 in x0
  i1 = ((s-1)*segN) + (1:segN); % end indices of seg s in x1
  tmp = x0(i0) - x1(i1);

  % If interface crosses straight<->corner, adjust k1 offset like square_bc.
  % In our ordering: odd=straight, even=corner.
  nextIsCorner = mod(s+1,2)==0;
  thisIsCorner = mod(s,2)==0;
  if nextIsCorner && ~thisIsCorner
    % straight -> corner at boundary: k1 shift
    tmp(4) = x0(i0(4)) - x1(i1(4)) + k01 - k02;
  elseif ~nextIsCorner && thisIsCorner
    % corner -> straight
    tmp(4) = x0(i0(4)) - x1(i1(4)) - k01 + k02;
  end

  cont = [cont; tmp(:)];
end

% Closure: start of seg1 equals end of seg nSeg
closure = x0(1:segN) - x1(((nSeg-1)*segN)+(1:segN));
% closure interface is corner -> straight (seg10 is corner)
closure(4) = x0(4) - x1(((nSeg-1)*segN)+4) - k01 + k02;

% No additional end constraints for the closed-chain formulation.
% Closure + gauge constraints above are sufficient.

fbc = [anchor; cont; closure];
end
