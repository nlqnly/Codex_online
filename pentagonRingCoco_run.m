function pentagonRingCoco_run(varargin)
% pentagonRingCoco_run
% Proper rewrite using COCO msbvp_v1 with 10 explicit segments.

%% Parameters
P = struct();
P.runName = 'pent_ring';
P.cleanupCocoRunData = false;
P.pr = 1/3;
P.h2t = 1/4;
P.cornerRadius_mm = 2;
P.edgeLength_mm = 80;
P.k01 = 0;
P.k02 = 1;
P.eta = 1.0;
P.Y0 = 0;
P.Yspan = [0 1.0];
P.NAdapt = 10;
P.ItMX = 3000;
P.NPR = 2;
P.saveDPI = 300;
P.saveVector = true;
P.axisPaddingFrac = 0.03;
P = parseNameValue(P, varargin{:});

%% Globals used by segment ODE
global a b k01 k02 ar pentSegLengths pentNumSeg
k01 = P.k01; k02 = P.k02;
pentNumSeg = 10;
R = P.cornerRadius_mm;
s = P.edgeLength_mm;
ar = s/R;
l1 = ar - 2;
l2 = 2*pi/5;
pentSegLengths = repmat([l1, l2], 1, 5);
if P.eta ~= 1
  pentSegLengths(end-1) = P.eta*pentSegLengths(end-1);
end
lambda = 1-(192/pi^5)./P.h2t.*(tanh(pi*P.h2t/2)+1/3^5*tanh(3*pi*P.h2t/2)+1/5^5*tanh(5*pi*P.h2t/2));
a = (1+P.pr)/(2*lambda);
b = a*P.h2t^2;

%% Build initial data for 10 explicit collocation segments
nEdges = 5;
turn = 2*pi/nEdges;
Rc = ar/(2*sin(pi/nEdges));
verts = zeros(nEdges,3);
for i = 1:nEdges
  ang = (i-1)*turn;
  verts(i,:) = [0, Rc*cos(ang), Rc*sin(ang)];
end

qI = [1 0 0 0];
t0 = [0 1];
coll_args = {};
for i = 1:nEdges
  is = 2*i-1;
  ic = 2*i;
  r = verts(i,:);
  xs = [0,0,0, k01,0,0, r, qI];
  xc = [0,0,0, k02,0,0, r, qI];

  % coll_isol2seg expects size(x0,1) == numel(t0).
  % Each segment here is a 13D ODE, so x0 must be 2x13 for t0=[0 1].
  xseg_s = [xs; xs];
  xseg_c = [xc; xc];

  % In msbvp, per-segment coll constructors must NOT introduce named
  % parameters individually; msbvp will glue the shared parameter copies and
  % assign the external name once at the msbvp level.
  coll_args = [coll_args, {@pent10, t0, xseg_s, P.Y0}]; %#ok<AGROW>
  coll_args = [coll_args, {@pent10, t0, xseg_c, P.Y0}]; %#ok<AGROW>
end

%% COCO msbvp setup
try
  coco_use_recipes_toolbox coll_v1 msbvp_v1
catch ME
  error('COCO recipes not found. Add coll_v1 and msbvp_v1 to MATLAB path. Error: %s', ME.message);
end

bc_data = struct('nSeg',10,'segN',13,'k01',k01,'k02',k02);
prob = coco_prob();
% For this COCO msbvp API, pass the BC function immediately after the last
% coll segment. The optional 'end-coll' token is only needed when you want
% to separate coll args from a pnames cell in ambiguous parsing cases.
prob = msbvp_isol2segs(prob, '', coll_args{:}, @pent10_bc, @pent10_bc_DFDX, bc_data);
prob = coco_set(prob, 'cont', 'NAdapt', P.NAdapt, 'ItMX', P.ItMX, 'NPR', P.NPR);
prob = coco_set(prob, 'cont', 'LogLevel', [1 0]);

%% Run continuation
coco(prob, P.runName, [], 1, {'Y'}, P.Yspan);

%% Postprocess
resultsDir = fullfile(pwd, 'results');
if ~exist(resultsDir,'dir'), mkdir(resultsDir); end
try
  bd = coco_bd_read(P.runName);
  labs = coco_bd_labs(bd);
catch ME
  warning('Could not read COCO bifurcation data: %s', ME.message);
  return;
end
if isempty(labs)
  warning('No solution labels found (continuation likely failed).');
  return;
end
midIdx = max(1, floor(numel(labs)/2));
pickLabs = unique([labs(1), labs(midIdx), labs(end)]);

fig = figure('Color','w'); hold on;
plotData = struct('runName',P.runName,'params',P,'labs',pickLabs,'curves',[]);
for i = 1:numel(pickLabs)
  lab = pickLabs(i);
  segs = msbvp_read_solution('', P.runName, lab);
  X=[]; Y=[]; Z=[];
  for sIdx = 1:numel(segs)
    sol = segs{sIdx};
    X = [X; sol.x(:,7)];
    Y = [Y; sol.x(:,8)];
    Z = [Z; sol.x(:,9)];
  end
  plotringTwi(X,Y,Z,1);
  plotData.curves(i).lab = lab;
  plotData.curves(i).p = segs{1}.p;
  plotData.curves(i).X = X;
  plotData.curves(i).Y = Y;
  plotData.curves(i).Z = Z;
end

axis off; axis vis3d; view(45,30); camproj perspective;
applyAutoAxisLimits(gca, plotData, P.axisPaddingFrac);
axis(gca,'equal'); daspect(gca,[1 1 1]);

stamp = datestr(now,'yyyymmdd_HHMMSS');
base = fullfile(resultsDir, sprintf('%s_%s', P.runName, stamp));
save([base '_plotdata.mat'], 'plotData');
writePlotDataCSV([base '_plotdata.csv'], plotData);
print(fig, [base '_config.png'], '-dpng', sprintf('-r%d', P.saveDPI));
if P.saveVector
  print(fig, [base '_config.pdf'], '-dpdf');
end

if P.cleanupCocoRunData
  runPath = fullfile(pwd, 'data', P.runName);
  if exist(runPath,'dir')
    rmdir(runPath,'s');
  end
end
end

function P = parseNameValue(P, varargin)
if mod(numel(varargin),2)~=0
  error('Name-value arguments must come in pairs.');
end
for k=1:2:numel(varargin)
  if ~isfield(P, varargin{k})
    error('Unknown parameter: %s', varargin{k});
  end
  P.(varargin{k}) = varargin{k+1};
end
end

function applyAutoAxisLimits(ax, plotData, padFrac)
Xs=[]; Ys=[]; Zs=[];
for i=1:numel(plotData.curves)
  Xs=[Xs; plotData.curves(i).X(:)];
  Ys=[Ys; plotData.curves(i).Y(:)];
  Zs=[Zs; plotData.curves(i).Z(:)];
end
V=[Xs Ys Zs]; V=V(all(isfinite(V),2),:);
if isempty(V), return; end
xmin=min(V(:,1)); xmax=max(V(:,1));
ymin=min(V(:,2)); ymax=max(V(:,2));
zmin=min(V(:,3)); zmax=max(V(:,3));
span=max([xmax-xmin, ymax-ymin, zmax-zmin, eps]);
pad=padFrac*span;
xlim(ax,[xmin-pad xmax+pad]);
ylim(ax,[ymin-pad ymax+pad]);
zlim(ax,[zmin-pad zmax+pad]);
end

function writePlotDataCSV(path, plotData)
fid=fopen(path,'w');
if fid<0, error('Cannot open %s', path); end
fprintf(fid,'lab,p,idx,X,Y,Z\n');
for i=1:numel(plotData.curves)
  lab=plotData.curves(i).lab;
  p=plotData.curves(i).p;
  X=plotData.curves(i).X; Y=plotData.curves(i).Y; Z=plotData.curves(i).Z;
  for j=1:numel(X)
    fprintf(fid,'%d,%.16g,%d,%.16g,%.16g,%.16g\n', lab, p, j, X(j), Y(j), Z(j));
  end
end
fclose(fid);
end
