function glmSinglePlot(view,overlayNum,scanNum,x,y,z,roi)
% glmSinglePlot(view,overlayNum,scanNum,x,y,z,roi)
% Plot the selected voxel's trial betas and fitted HRF, with ROI diagnostics.

analysis = viewGet(view,'analysis');
if isempty(analysis) || ~isstruct(analysis.params) || ~isfield(analysis.params,'pglGLMsingle')
  return
end
fit = analysis.params.pglGLMsingle;
shape = fit.shape(:)';
coords = [x y z];
if numel(coords) ~= 3 || any(~isfinite(coords) | coords ~= fix(coords) | coords < 1 | coords > shape)
  return
end
% The voxel title reports the R2 for the model whose betas are plotted.
% Older exports put their single R2 overlay first as well.
r2Name = analysis.overlays(1).name;
r2 = viewGet(view,'overlayData',scanNum,1);
if isempty(r2), return, end

% PGL flattens its voxel axis in C order, with z varying fastest.
voxel = ((x-1)*shape(2) + y-1)*shape(3) + z;
file = fullfile(viewGet(view,'analysisDir'),fit.betaFile);
try
  % MATLAB presents the HDF5 dimensions in reverse order.
  betas = h5read(file,'/betas',[1 voxel],[fit.nTrials 1]);
catch err
  warning('(glmSinglePlot) Could not read trial betas from %s. %s',file,err.message);
  return
end

labels = fit.conditionLabels;
nConditions = numel(labels);
medians = nan(1,nConditions);
means = nan(1,nConditions);
noiseVariances = nan(1,nConditions);
repeatCounts = zeros(1,nConditions);
conditionBetas = cell(1,nConditions);
for condition = 1:nConditions
  values = betas(fit.conditionIndices(:) == condition & isfinite(betas(:)));
  conditionBetas{condition} = values;
  if ~isempty(values), medians(condition) = median(values); end
  repeatCounts(condition) = numel(values);
  if repeatCounts(condition) >= 2
    values = double(values);
    means(condition) = mean(values);
    noiseVariances(condition) = var(values,0);
  end
end

% Estimate single-trial ncsnr with equal weight per repeated condition.
% Correct the variance of condition means for noise left after averaging.
repeated = repeatCounts >= 2;
ncsnrLabel = 'ncsnr = n/a';
if nnz(repeated) >= 2
  noiseVariance = mean(noiseVariances(repeated));
  if isfinite(noiseVariance) && noiseVariance > 0
    residualNoise = mean(noiseVariances(repeated)./repeatCounts(repeated));
    signalVariance = max(var(means(repeated),0)-residualNoise,0);
    ncsnrLabel = sprintf('ncsnr = %.3g',sqrt(signalVariance/noiseVariance));
  end
end

if nargin < 7, roi = {}; end
nOverlays = numel(analysis.overlays);
overlayNames = {analysis.overlays.name};
ncsnrOverlay = find(strcmp(overlayNames,'ncsnr'),1);
typeDOverlay = find(strcmp(overlayNames,'Type D R2'),1);
hasScatter = ~isempty(ncsnrOverlay) && ~isempty(typeDOverlay);
panelsPerROI = nOverlays + hasScatter;
rowsPerROI = ceil(panelsPerROI/2);
nRows = 2 + numel(roi)*rowsPerROI;

graph = selectGraphWin(0,'replace');
set(graph,'Name','GLMsingle voxel','NumberTitle','off');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Condition medians and individual trial betas
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
betaAxes = subplot(nRows,2,[1 2],'Parent',graph);
bar(betaAxes,1:nConditions,medians,0.8,'FaceColor',[0.54 0.68 0.83]);
hold(betaAxes,'on');
for condition = 1:nConditions
  values = conditionBetas{condition};
  if isempty(values), continue, end
  offsets = 0;
  if numel(values) > 1, offsets = linspace(-0.29,0.29,numel(values)); end
  scatter(betaAxes,condition+offsets,values,19,[0.12 0.20 0.28],'filled');
end
hold(betaAxes,'off');
set(betaAxes,'XLim',[0.5 nConditions+0.5],'XTick',[]);
xlabel(betaAxes,'Betas');
ylabel(betaAxes,fit.betaLabel);
title(betaAxes,sprintf('Voxel [%d %d %d]   %s = %.3g%%   %s',x,y,z,r2Name,r2(x,y,z),ncsnrLabel));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% GLMsingle's selected HRF template for this voxel
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
hrfAxes = subplot(nRows,2,[3 4],'Parent',graph);
column = fit.hrfColumns(voxel);
if column > 0 && column <= size(fit.hrfLibrary,2)
  plot(hrfAxes,fit.hrfTimes,fit.hrfLibrary(:,column),'LineWidth',1.5);
else
  text(hrfAxes,0.5,0.5,'No fitted HRF for this voxel', ...
       'Units','normalized','HorizontalAlignment','center');
end
xlabel(hrfAxes,'Time (s)');
ylabel(hrfAxes,'Normalized response');
title(hrfAxes,'Fitted HRF');
if ~isempty(roi)
  plotROIs(graph,view,scanNum,roi,shape,overlayNames,typeDOverlay,ncsnrOverlay,nRows,rowsPerROI);
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ROI histograms use mrTools' masks, including clipAcrossOverlays.
% The scatter uses the intersection of the two plotted overlay masks.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function plotROIs(graph,view,scanNum,roi,shape,overlayNames,typeDOverlay,ncsnrOverlay,nRows,rowsPerROI)
[maskCells,volumeCells] = maskOverlay(view,1:numel(overlayNames),scanNum);
masks = reshape(maskCells{1},prod(shape),[]);
volumes = reshape(volumeCells{1},prod(shape),[]);

for roiNum = 1:numel(roi)
  coords = getROICoordinates(view,roi{roiNum},scanNum);
  indices = zeros(0,1);
  if ~isempty(coords)
    indices = unique(sub2ind(shape,coords(1,:),coords(2,:),coords(3,:)))';
  end
  nTotal = numel(indices);
  values = volumes(indices,:);
  passed = masks(indices,:) & isfinite(values);
  firstPanel = 5 + (roiNum-1)*2*rowsPerROI;

  for overlay = 1:numel(overlayNames)
    ax = subplot(nRows,2,firstPanel+overlay-1,'Parent',graph);
    kept = values(passed(:,overlay),overlay);
    histogram(ax,kept);
    xlabel(ax,overlayNames{overlay},'Interpreter','none');
    ylabel(ax,'Voxels');
    title(ax,roiTitle(roi{roiNum}.name,nnz(passed(:,overlay)),nTotal),'Interpreter','none');
    if ~isempty(kept)
      average = mean(kept);
      marker = xline(ax,average,'--',sprintf('%.3g',average), ...
                     'DisplayName','Mean','LineWidth',1.25);
      legend(ax,marker,'Location','best');
    end
  end

  if ~isempty(typeDOverlay) && ~isempty(ncsnrOverlay)
    both = passed(:,typeDOverlay) & passed(:,ncsnrOverlay);
    ax = subplot(nRows,2,firstPanel+numel(overlayNames),'Parent',graph);
    scatter(ax,values(both,typeDOverlay),values(both,ncsnrOverlay),12,'filled');
    xlabel(ax,'Type D R^2 (%)');
    ylabel(ax,'ncsnr');
    title(ax,roiTitle(roi{roiNum}.name,nnz(both),nTotal),'Interpreter','none');
  end
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Report the passing fraction of all in-grid ROI voxels.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function label = roiTitle(name,nPassed,nTotal)
percent = 100*nPassed/max(1,nTotal);
label = sprintf('%s   %d / %d voxels (%.1f%%)',name,nPassed,nTotal,percent);
end
