% Motion-onset PSTHs for m002, session 05. Run after review_photodiode.

% No raw spike samples or PTB times enter the PSTHs: both inputs use ADC s.
repoDir=fileparts(mfilename('fullpath')); addpath(repoDir);
dayDir='R:\Basic_Sciences\Phys\SenzaiLab\Aparna\Data_by_mouse\m002\small-spread-neuropixel-config\2026-09-25';
pipelineDir=fullfile(dayDir,'ad_session_2026_09_25');
sessionDir=fullfile(pipelineDir,'sessions','session_05');
neuralDir=fullfile(sessionDir,'neural','ProbeA');
resultDir=fullfile(repoDir,'results','m002_20260925');
timingFile=fullfile(resultDir,'photodiode','photodiode_review.mat');
outDir=fullfile(resultDir,'motion_psths');
unitDir=fullfile(outDir,'units'); if ~isfolder(unitDir), mkdir(unitDir); end
overlayDir=fullfile(outDir,'unit_overlays'); if ~isfolder(overlayDir), mkdir(overlayDir); end

% Good-unit definition: same KSLabel list as RF mapping.
labelFile=fullfile(neuralDir,'cluster_KSLabel.tsv');
window_s=[-1 3]; binWidth_s=0.020; % 20 ms, no smoothing
edges_s=window_s(1):binWidth_s:window_s(2);
centers_s=(edges_s(1:end-1)+edges_s(2:end))/2;

%% Verify clocks and spike-row lineage
timing=load(timingFile,'matchedTrials','clockComparison','rawFile');
assert(strcmp(timing.clockComparison.timeReference,'recorded ADC timestamp minus first ADC timestamp'));
trials=timing.matchedTrials;
assert(height(trials)==480 && all(trials.MotionCompleted));
assert(all(trials.MouseFacing_deg==180));
sessionInfoFile=fullfile(sessionDir,'session_info.npz');
sessionName=readNpzScalar(sessionInfoFile,'session_name');
assert(readNpzScalar(sessionInfoFile,'session_number')==5 && readNpzScalar(sessionInfoFile,'session_id')==4);
assert(sessionName=="head-fixed-360-stars",'Unexpected sorted recording.');
assert(readNpzScalar(sessionInfoFile,'time_reference')=="session_local_adc_seconds");
sessionDuration_s=readNpzScalar(sessionInfoFile,'duration_s');
globalADCStart_s=readNpzScalar(sessionInfoFile,'adc_global_start_s');
adcFolder=fileparts(timing.rawFile);
metadata=jsondecode(fileread(fullfile(fileparts(fileparts(adcFolder)),'structure.oebin')));
streams=metadata.continuous; if isstruct(streams), streams=num2cell(streams); end
ai=find(cellfun(@(x) contains(string(x.folder_name),'OneBox-ADC'),streams)); assert(isscalar(ai));
adc=streams{ai}; rawInfo=dir(timing.rawFile); nADC=rawInfo.bytes/(2*adc.num_channels);
rawEndpoints=readNpyNumeric(fullfile(adcFolder,'timestamps.npy'),[0;nADC-1]);
assert(abs((rawEndpoints(2)-rawEndpoints(1)+1/adc.sample_rate)-sessionDuration_s)<1e-7, ...
    'Raw ADC duration does not match sorted session metadata.');

% Confirm the ADC sync-map target used for spike conversion is raw ADC time
% rebased to the recording start, then offset into the concatenated session.
rawTTL=readNpyNumeric(fullfile(fileparts(fileparts(adcFolder)),'events',adc.folder_name,'TTL','timestamps.npy'));
syncFlat=readNpyNumeric(fullfile(pipelineDir,'OneBox-ADC','sync_map.npy'));
syncMap=reshape(syncFlat,2,[])';
globalTTL=syncMap(syncMap(:,2)>=globalADCStart_s & ...
    syncMap(:,2)<globalADCStart_s+sessionDuration_s,2);
assert(numel(globalTTL)==numel(rawTTL),'ADC sync-map landmarks do not match this recording.');
clockChecks.maxADCTargetMismatch_s=max(abs((globalTTL-globalADCStart_s)-(rawTTL-rawEndpoints(1))));
assert(clockChecks.maxADCTargetMismatch_s<1e-7,'Spike target clock differs from photodiode clock.');
spikeTimes_s=readNpyNumeric(fullfile(neuralDir,'adc_spike_times.npy'));
spikeClusters=readNpyNumeric(fullfile(neuralDir,'spike_clusters.npy'));
assert(numel(spikeTimes_s)==numel(spikeClusters) && all(isfinite(spikeTimes_s)));
assert(all(spikeTimes_s>=0 & spikeTimes_s<sessionDuration_s));

% Check 512 spread-out original rows against the source arrays; do not apply
% the concatenation offset again to the already-local split spike times.
checkRows=unique(round(linspace(0,numel(spikeTimes_s)-1,512)))';
originalRows=readNpyNumeric(fullfile(neuralDir,'original_spike_indices.npy'),checkRows);
originalADC=readNpyNumeric(fullfile(pipelineDir,'ProbeA','adc_spike_times.npy'),originalRows);
originalClusters=readNpyNumeric(fullfile(pipelineDir,'ProbeA','kilosort','spike_clusters.npy'),originalRows);
clockChecks.maxSpikeLineageMismatch_s=max(abs((originalADC-globalADCStart_s)-spikeTimes_s(checkRows+1)));
assert(clockChecks.maxSpikeLineageMismatch_s<1e-9 && ...
    isequal(originalClusters,spikeClusters(checkRows+1)),'Split spike rows do not match source arrays.');
clockChecks.spikeRowsChecked=numel(checkRows);
clockChecks.adcTTLLandmarksChecked=numel(rawTTL);
clockChecks.timeReference='session_local_adc_seconds';
clockChecks.sessionName=sessionName;
fprintf('Clock verified: %d ADC TTL landmarks; %d original spike rows.\n',numel(rawTTL),numel(checkRows));
fprintf('Maximum ADC target mismatch %.9g s; spike lineage mismatch %.9g s.\n', ...
    clockChecks.maxADCTargetMismatch_s,clockChecks.maxSpikeLineageMismatch_s);

%% Select good units and group all trials by original heading and speed
labels=readtable(labelFile,'FileType','text','Delimiter','\t','TextType','string');
unitIDs=labels.cluster_id(labels.KSLabel=="good");
assert(numel(unique(unitIDs))==numel(unitIDs) && numel(unitIDs)==131);
headings_deg=unique(trials.Heading_deg); speeds_cm_s=unique(trials.Speed_cm_s);
assert(isequal(headings_deg,(0:45:315)') && isequal(speeds_cm_s,[90;180]));
assert(all(trials.MotionOnsetADC_s+window_s(1)>=0) && ...
    all(trials.MotionOnsetADC_s+window_s(2)<sessionDuration_s),'Incomplete trial windows.');
nUnits=numel(unitIDs); nTrials=height(trials); nBins=numel(centers_s);
trialCounts=zeros(nUnits,nTrials,nBins,'uint32');
meanRate_Hz=zeros(nUnits,numel(headings_deg),numel(speeds_cm_s),nBins);
semRate_Hz=meanRate_Hz; repeats=zeros(numel(headings_deg),numel(speeds_cm_s));
for h=1:numel(headings_deg)
    for v=1:numel(speeds_cm_s)
        rows=trials.Heading_deg==headings_deg(h) & trials.Speed_cm_s==speeds_cm_s(v);
        repeats(h,v)=nnz(rows); assert(repeats(h,v)==30);
    end
end
unitSummary=table(unitIDs,zeros(nUnits,1),false(nUnits,1), ...
    'VariableNames',{'ClusterID','SessionSpikeCount','PresentInSession'});
for u=1:nUnits
    spikes=sort(spikeTimes_s(spikeClusters==unitIDs(u)));
    unitSummary.SessionSpikeCount(u)=numel(spikes); unitSummary.PresentInSession(u)=~isempty(spikes);
    % Every trial is included, even if it contains zero spikes.
    for t=1:nTrials
        onset=trials.MotionOnsetADC_s(t);
        lo=lowerBound(spikes,onset+window_s(1));
        hi=lowerBound(spikes,onset+window_s(2));
        relative=spikes(lo:hi-1)-onset; % half-open window [start,end)
        counts=histcounts(relative,edges_s);
        assert(sum(counts)==numel(relative),'Trial spike count was not conserved.');
        trialCounts(u,t,:)=uint32(counts);
    end
    for h=1:numel(headings_deg)
        for v=1:numel(speeds_cm_s)
            rows=trials.Heading_deg==headings_deg(h) & trials.Speed_cm_s==speeds_cm_s(v);
            rates=reshape(double(trialCounts(u,rows,:)),nnz(rows),nBins)/binWidth_s;
            meanRate_Hz(u,h,v,:)=mean(rates,1);
            semRate_Hz(u,h,v,:)=std(rates,0,1)/sqrt(nnz(rows));
        end
    end
    if mod(u,20)==0 || u==nUnits, fprintf('Counted spikes for unit %d / %d\n',u,nUnits); end
end
settings=struct('window_s',window_s,'binWidth_s',binWidth_s,'smoothing','none', ...
    'timeReference','session_local_adc_seconds','alignment','measured ADC3 motion onset', ...
    'unitSelection','cluster_KSLabel.tsv: KSLabel == good','mouseFacing_deg',180, ...
    'headings','original logged degrees','uncertainty','SEM across all 30 trials');
save(fullfile(outDir,'motion_psths.mat'),'trialCounts','meanRate_Hz','semRate_Hz', ...
    'centers_s','edges_s','headings_deg','speeds_cm_s','repeats','unitIDs','unitSummary', ...
    'trials','settings','clockChecks','labelFile','timingFile','neuralDir','sessionInfoFile','-v7.3');

%% Plot eight headings by two separate speed columns, one image per unit
% One common y scale per unit permits direct comparison across conditions.
for u=1:nUnits
    fig=figure('Visible','off','Color','w','Position',[40 40 1350 1500]);
    layout=tiledlayout(8,2,'TileSpacing','compact','Padding','compact');
    upper=reshape(meanRate_Hz(u,:,:,:)+semRate_Hz(u,:,:,:),[],1);
    yMax=max(1,1.08*max(upper));
    for h=1:numel(headings_deg)
        for v=1:numel(speeds_cm_s)
            ax=nexttile((h-1)*2+v); hold(ax,'on');
            m=reshape(meanRate_Hz(u,h,v,:),1,[]); e=reshape(semRate_Hz(u,h,v,:),1,[]);
            color=[0.15 0.35 0.7];
            fill(ax,[centers_s fliplr(centers_s)],[max(0,m-e) fliplr(m+e)], ...
                color,'FaceAlpha',0.18,'EdgeColor','none','HandleVisibility','off');
            plot(ax,centers_s,m,'Color',color,'LineWidth',1.1);
            xline(ax,0,'k-','HandleVisibility','off');
            % Dashed line marks mean measured offset, not a forced 2 s boundary.
            rows=trials.Heading_deg==headings_deg(h) & trials.Speed_cm_s==speeds_cm_s(v);
            measuredOffset=mean(trials.MotionOffsetADC_s(rows)-trials.MotionOnsetADC_s(rows));
            xline(ax,measuredOffset,'k--','HandleVisibility','off');
            xlim(ax,window_s); ylim(ax,[0 yMax]); xticks(ax,-1:3); grid(ax,'on');
            title(ax,sprintf('%d deg | %d cm/s | n = %d',headings_deg(h),speeds_cm_s(v),repeats(h,v)));
            if v==1, ylabel(ax,'Firing rate (Hz)'); end
            if h==numel(headings_deg), xlabel(ax,'Time from motion onset (s)'); end
        end
    end
    title(layout,sprintf('m002 | 2026-09-25 | Cluster %d | KSLabel: good | Mouse facing 180 deg\n20 ms bins, no smoothing | Mean +/- SEM | Solid: motion onset; dashed: mean motion offset',unitIDs(u)));
    exportgraphics(fig,fullfile(unitDir,sprintf('unit_%04d.png',unitIDs(u))),'Resolution',130);
    close(fig);

    % BEGIN heading-overlay plot
    % Eight mean PSTHs in consistent heading colors; separate speed panels.

    headingColors = [
        0.05 0.15 0.45; % dark blue
        0.15 0.45 0.85; % med blue
        0.35 0.10 0.55; % dark purple
        0.85 0.15 0.20; % med red
        0.50 0.05 0.10; % dark red
        0.98 0.55 0.55; % light red
        0.75 0.55 0.92; % light purple
        0.55 0.80 0.98; % light blue
    ];

    % headingColors=[0.000 0.447 0.741;0.850 0.325 0.098;0.929 0.694 0.125; ...
    %     0.494 0.184 0.556;0.466 0.674 0.188;0.301 0.745 0.933; ...
    %     0.635 0.078 0.184;0.200 0.200 0.200];
    assert(numel(headings_deg)==size(headingColors,1));
    fig=figure('Visible','off','Color','w','Position',[40 40 1450 600]);
    layout=tiledlayout(1,numel(speeds_cm_s),'TileSpacing','compact','Padding','loose');
    for v=1:numel(speeds_cm_s)
        ax=nexttile(v); hold(ax,'on'); headingLines=gobjects(numel(headings_deg),1);
        for h=1:numel(headings_deg)
            m=reshape(meanRate_Hz(u,h,v,:),1,[]);
            headingLines(h)=plot(ax,centers_s,m,'Color',headingColors(h,:), ...
                'LineWidth',1.2,'DisplayName',sprintf('%d deg',headings_deg(h)));
        end
        xline(ax,0,'k-','LineWidth',1.0,'HandleVisibility','off');
        speedRows=trials.Speed_cm_s==speeds_cm_s(v);
        measuredOffset=mean(trials.MotionOffsetADC_s(speedRows)-trials.MotionOnsetADC_s(speedRows));
        xline(ax,measuredOffset,'k--','LineWidth',1.0,'HandleVisibility','off');
        xlim(ax,window_s); ylim(ax,[0 yMax]); xticks(ax,-1:3); grid(ax,'on');
        xlabel(ax,'Time from motion onset (s)'); ylabel(ax,'Firing rate (Hz)');
        title(ax,sprintf('%d cm/s | %d trials per heading',speeds_cm_s(v),repeats(1,v)));
    end
    headingLegend=legend(ax,headingLines,'Location','eastoutside');
    headingLegend.Layout.Tile='east'; headingLegend.Title.String='Heading';
    title(layout,sprintf('m002 | 2026-09-25 | Cluster %d | KSLabel: good | Mouse facing 180 deg\nMean PSTHs | 20 ms bins, no smoothing | Solid: motion onset; dashed: mean motion offset',unitIDs(u)));
    drawnow;
    exportgraphics(fig,fullfile(overlayDir,sprintf('unit_%04d_overlay.png',unitIDs(u))),'Resolution',150);
    close(fig);
    % END heading-overlay plot

    gaussianOverlayDir=fullfile(outDir,'unit_overlays_gaussian');
    if ~isfolder(gaussianOverlayDir), mkdir(gaussianOverlayDir); end
    gaussianSigma_s=0.040; % 40 ms standard deviation; 20 ms bins
    gaussianSigmaBins=gaussianSigma_s/binWidth_s;
    gaussianRadius=ceil(4*gaussianSigmaBins);
    gaussianX=-gaussianRadius:gaussianRadius;
    gaussianKernel=exp(-0.5*(gaussianX/gaussianSigmaBins).^2);
    gaussianKernel=gaussianKernel/sum(gaussianKernel);
    % BEGIN Gaussian heading-overlay plot
    % Eight mean PSTHs in consistent heading colors; separate speed panels.

    headingColors = [
        0.05 0.15 0.45; % dark blue
        0.15 0.45 0.85; % med blue
        0.35 0.10 0.55; % dark purple
        0.85 0.15 0.20; % med red
        0.50 0.05 0.10; % dark red
        0.98 0.55 0.55; % light red
        0.75 0.55 0.92; % light purple
        0.55 0.80 0.98; % light blue
    ];

    % headingColors=[0.000 0.447 0.741;0.850 0.325 0.098;0.929 0.694 0.125; ...
    %     0.494 0.184 0.556;0.466 0.674 0.188;0.301 0.745 0.933; ...
    %     0.635 0.078 0.184;0.200 0.200 0.200];
    assert(numel(headings_deg)==size(headingColors,1));
    fig=figure('Visible','off','Color','w','Position',[40 40 1450 600]);
    layout=tiledlayout(1,numel(speeds_cm_s),'TileSpacing','compact','Padding','loose');
    for v=1:numel(speeds_cm_s)
        ax=nexttile(v); hold(ax,'on'); headingLines=gobjects(numel(headings_deg),1);
        for h=1:numel(headings_deg)
            m=reshape(meanRate_Hz(u,h,v,:),1,[]);
            % Symmetric Gaussian, renormalized at window edges to preserve constants.
            m=conv(m,gaussianKernel,'same')./conv(ones(size(m)),gaussianKernel,'same');
            headingLines(h)=plot(ax,centers_s,m,'Color',headingColors(h,:), ...
                'LineWidth',1.2,'DisplayName',sprintf('%d deg',headings_deg(h)));
        end
        xline(ax,0,'k-','LineWidth',1.0,'HandleVisibility','off');
        speedRows=trials.Speed_cm_s==speeds_cm_s(v);
        measuredOffset=mean(trials.MotionOffsetADC_s(speedRows)-trials.MotionOnsetADC_s(speedRows));
        xline(ax,measuredOffset,'k--','LineWidth',1.0,'HandleVisibility','off');
        xlim(ax,window_s); ylim(ax,[0 yMax]); xticks(ax,-1:3); grid(ax,'on');
        xlabel(ax,'Time from motion onset (s)'); ylabel(ax,'Firing rate (Hz)');
        title(ax,sprintf('%d cm/s | %d trials per heading',speeds_cm_s(v),repeats(1,v)));
    end
    headingLegend=legend(ax,headingLines,'Location','eastoutside');
    headingLegend.Layout.Tile='east'; headingLegend.Title.String='Heading';
    title(layout,sprintf('m002 | 2026-09-25 | Cluster %d | KSLabel: good | Mouse facing 180 deg\nMean PSTHs | 20 ms bins, Gaussian sigma = 40 ms | Solid: motion onset; dashed: mean motion offset',unitIDs(u)));
    drawnow;
    exportgraphics(fig,fullfile(gaussianOverlayDir,sprintf('unit_%04d_overlay_gaussian.png',unitIDs(u))),'Resolution',150);
    close(fig);
    % END Gaussian heading-overlay plot

    if mod(u,20)==0 || u==nUnits, fprintf('Plotted unit %d / %d\n',u,nUnits); end
end
fprintf('Saved %d unit plots, %d heading overlays, and motion_psths.mat to %s\n',nUnits,nUnits,outDir);



%% Population heatmaps from saved PSTH rates
% Uses saved PSTHs; reads spikes only to rank exact measured motion blocks.
heat=load(fullfile(outDir,'motion_psths.mat'),'meanRate_Hz','unitIDs', ...
    'headings_deg','speeds_cm_s','centers_s','edges_s','trials','settings','neuralDir');
heatmapDir=fullfile(outDir,'heatmaps'); if ~isfolder(heatmapDir), mkdir(heatmapDir); end
% Rank by total spikes / total exposure in the actual motion blocks, pooled
% over all 480 trials. Exclude baseline and post-motion; use raw Hz to rank.
rankSpikes=readNpyNumeric(fullfile(heat.neuralDir,'adc_spike_times.npy'));
rankClusters=readNpyNumeric(fullfile(heat.neuralDir,'spike_clusters.npy'));
assert(numel(rankSpikes)==numel(rankClusters));
motionBounds=reshape([heat.trials.MotionOnsetADC_s heat.trials.MotionOffsetADC_s]',[],1);
assert(all(diff(motionBounds)>0),'Motion blocks overlap or are out of order.');
motionExposure_s=sum(heat.trials.MotionOffsetADC_s-heat.trials.MotionOnsetADC_s);
motionMeanRate_Hz=zeros(numel(heat.unitIDs),1);
for u=1:numel(heat.unitIDs)
    s=rankSpikes(rankClusters==heat.unitIDs(u));
    % histcounts includes the final edge; exclude it for half-open blocks.
    s=s(s>=motionBounds(1) & s<motionBounds(end));
    blockCounts=histcounts(s,motionBounds);
    motionMeanRate_Hz(u)=sum(blockCounts(1:2:end))/motionExposure_s;
end
[~,heatmapRowOrder]=sortrows([-motionMeanRate_Hz double(heat.unitIDs)],[1 2]);
heatmapUnitIDs=heat.unitIDs(heatmapRowOrder);
motionMeanRate_Hz=motionMeanRate_Hz(heatmapRowOrder);
assert(all(diff(motionMeanRate_Hz)<=0),'Motion rates are not descending.');
clear rankSpikes rankClusters
fprintf('Heatmap rows sorted by pooled measured-motion firing rate: %.6f to %.6f Hz.\n',motionMeanRate_Hz(1),motionMeanRate_Hz(end));
heatmapRates=heat.meanRate_Hz(heatmapRowOrder,:,:,:);
nHeatUnits=numel(heatmapUnitIDs); nHeatBins=numel(heat.centers_s);
assert(nHeatUnits==131 && all(isfinite(heatmapRates(:))) && all(heatmapRates(:)>=0));
unitPeak_Hz=max(reshape(heatmapRates,nHeatUnits,[]),[],2);
normalizationDenominator=unitPeak_Hz; normalizationDenominator(normalizationDenominator==0)=1;
assert(all(unitPeak_Hz>=0));
heatmapTickRows=unique([1:20:nHeatUnits nHeatUnits]);
for view=1:2
    if view==1
        viewName='rate_Hz'; colorLabel='Mean firing rate (Hz)';
        limits=[0 max(1,max(heatmapRates(:)))];
    else
        viewName='unit_normalized'; colorLabel='Rate / unit peak across all headings, speeds and time bins';
        limits=[0 1];
    end
    for v=1:numel(heat.speeds_cm_s)
        fig=figure('Visible','off','Color','w','Position',[40 40 1550 1250]);
        layout=tiledlayout(4,2,'TileSpacing','compact','Padding','loose');
        for h=1:numel(heat.headings_deg)
            ax=nexttile(h);
            matrix=reshape(heatmapRates(:,h,v,:),nHeatUnits,nHeatBins);
            if view==2, matrix=matrix./normalizationDenominator; end
            assert(isequal(size(matrix),[131 nHeatBins]) && all(isfinite(matrix(:))));
            imagesc(ax,heat.centers_s,1:nHeatUnits,matrix); hold(ax,'on');
            set(ax,'YDir','reverse'); clim(ax,limits); colormap(ax,parula(256));
            xline(ax,0,'w-','LineWidth',1.2,'HandleVisibility','off');
            rows=heat.trials.Heading_deg==heat.headings_deg(h) & ...
                heat.trials.Speed_cm_s==heat.speeds_cm_s(v);
            offset=mean(heat.trials.MotionOffsetADC_s(rows)-heat.trials.MotionOnsetADC_s(rows));
            xline(ax,offset,'w--','LineWidth',1.2,'HandleVisibility','off');
            xlim(ax,[heat.edges_s(1) heat.edges_s(end)]); ylim(ax,[0.5 nHeatUnits+0.5]);
            xticks(ax,-1:3); yticks(ax,heatmapTickRows);
            yticklabels(ax,string(heatmapUnitIDs(heatmapTickRows)));
            ylabel(ax,'Cluster ID (all 131 good units)');
            xlabel(ax,'Time from motion onset (s)');
            title(ax,sprintf('%d deg | %d cm/s | n = %d trials',heat.headings_deg(h),heat.speeds_cm_s(v),nnz(rows)));
        end
        cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String=colorLabel;
        title(layout,sprintf('m002 | 2026-09-25 | Population motion-onset PSTHs | %d cm/s | Mouse facing 180 deg\n20 ms bins, no smoothing | Motion rate: high to low (same order in all panels) | Solid: onset; dashed: mean motion offset',heat.speeds_cm_s(v)));
        drawnow;
        exportgraphics(fig,fullfile(heatmapDir,sprintf('population_%s_%d_cm_s.png',viewName,heat.speeds_cm_s(v))),'Resolution',150);
        close(fig);
    end
end
populationHeatmapSettings=struct('unitOrder',heatmapUnitIDs,'rowOrder',heatmapRowOrder, ...
    'sortRule','descending total spikes / total measured motion exposure, pooled over all headings and both speeds; cluster ID breaks ties', ...
    'motionMeanRate_Hz',motionMeanRate_Hz,'motionExposure_s',motionExposure_s, ...
    'unitPeak_Hz',unitPeak_Hz,'normalizedScale','rate divided by each unit maximum across all headings, speeds and time bins', ...
    'zeroPeakHandling','All-zero units remain zero','baselineSubtraction',false, ...
    'rawColorLimits',[0 max(1,max(heatmapRates(:)))],'normalizedColorLimits',[0 1], ...
    'smoothing','none','speedLayout','separate figure for each speed','headingLayout','eight panels per figure');
save(fullfile(outDir,'motion_psths.mat'),'populationHeatmapSettings','-append');
fprintf('Saved 4 population heatmaps (Hz and unit-normalized, both speeds) to %s\n',heatmapDir);


%% Baseline-subtracted heatmaps and units-by-heading matrices
% Trial baseline is the last stationary second: [motion onset-1, onset).
% Reuse PSTH counts for time courses; exact measured intervals for matrices.
base=load(fullfile(outDir,'motion_psths.mat'),'trialCounts','meanRate_Hz','unitIDs', ...
    'headings_deg','speeds_cm_s','centers_s','edges_s','trials','settings', ...
    'neuralDir','populationHeatmapSettings');
baselineWindow_s=[-1 0]; baselineDuration_s=diff(baselineWindow_s);
nBaseUnits=numel(base.unitIDs); nBaseTrials=height(base.trials);
nBaseBins=numel(base.centers_s); binWidth_s=base.settings.binWidth_s;
assert(nBaseUnits==131 && nBaseTrials==480);
baselineBins=base.edges_s(1:end-1)>=-1-1e-10 & base.edges_s(2:end)<=1e-10;
assert(nnz(baselineBins)==50 && abs(nnz(baselineBins)*binWidth_s-1)<1e-10);
baselineTrialRate_Hz=reshape(sum(double(base.trialCounts(:,:,baselineBins)),3), ...
    nBaseUnits,nBaseTrials)/baselineDuration_s;
motionDurations_s=base.trials.MotionOffsetADC_s-base.trials.MotionOnsetADC_s;
assert(all(motionDurations_s>0));
assert(all(base.trials.MotionOnsetADC_s-1>=base.trials.StationaryOnsetADC_s), ...
    'Baseline is not wholly inside the stationary phase.');
baselineBounds=reshape([base.trials.MotionOnsetADC_s-1 base.trials.MotionOnsetADC_s]',[],1);
motionBounds=reshape([base.trials.MotionOnsetADC_s base.trials.MotionOffsetADC_s]',[],1);
assert(all(diff(baselineBounds)>0) && all(diff(motionBounds)>0));
baseSpikes=readNpyNumeric(fullfile(base.neuralDir,'adc_spike_times.npy'));
baseClusters=readNpyNumeric(fullfile(base.neuralDir,'spike_clusters.npy'));
assert(numel(baseSpikes)==numel(baseClusters));
motionTrialRate_Hz=zeros(nBaseUnits,nBaseTrials);
for u=1:nBaseUnits
    s=baseSpikes(baseClusters==base.unitIDs(u));
    % Exclude the final edge explicitly: all intervals are half-open [a,b).
    during=s(s>=motionBounds(1) & s<motionBounds(end));
    counts=histcounts(during,motionBounds);
    motionTrialRate_Hz(u,:)=counts(1:2:end)./motionDurations_s';
    before=s(s>=baselineBounds(1) & s<baselineBounds(end));
    baselineCounts=histcounts(before,baselineBounds);
    assert(isequal(baselineCounts(1:2:end),baselineTrialRate_Hz(u,:)), ...
        'Raw baseline counts disagree with saved PSTH baseline bins.');
end

clear baseSpikes baseClusters

trialMotionChange_Hz=motionTrialRate_Hz-baselineTrialRate_Hz;
baselineCorrectedMean_Hz=zeros(size(base.meanRate_Hz));
baselineCorrectedSEM_Hz=baselineCorrectedMean_Hz;
conditionChange_Hz=zeros(nBaseUnits,numel(base.headings_deg),numel(base.speeds_cm_s));
conditionChangeSEM_Hz=conditionChange_Hz; conditionBaseline_Hz=conditionChange_Hz;
conditionRepeats=zeros(numel(base.headings_deg),numel(base.speeds_cm_s));
for h=1:numel(base.headings_deg)
    for v=1:numel(base.speeds_cm_s)
        rows=base.trials.Heading_deg==base.headings_deg(h) & ...
            base.trials.Speed_cm_s==base.speeds_cm_s(v);
        conditionRepeats(h,v)=nnz(rows); assert(nnz(rows)==30);
        conditionBaseline_Hz(:,h,v)=mean(baselineTrialRate_Hz(:,rows),2);
        conditionChange_Hz(:,h,v)=mean(trialMotionChange_Hz(:,rows),2);
        conditionChangeSEM_Hz(:,h,v)=std(trialMotionChange_Hz(:,rows),0,2)/sqrt(nnz(rows));
        for u=1:nBaseUnits
            trialRate=reshape(double(base.trialCounts(u,rows,:)),nnz(rows),nBaseBins)/binWidth_s;
            corrected=trialRate-baselineTrialRate_Hz(u,rows)';
            baselineCorrectedMean_Hz(u,h,v,:)=mean(corrected,1);
            baselineCorrectedSEM_Hz(u,h,v,:)=std(corrected,0,1)/sqrt(nnz(rows));
        end
    end
end
% Baseline mean must be zero in every unit/condition after subtraction.
zeroCheck=mean(baselineCorrectedMean_Hz(:,:,:,baselineBins),4);
assert(max(abs(zeroCheck(:)))<1e-10,'Baseline centering failed.');
expected=base.meanRate_Hz-reshape(conditionBaseline_Hz,nBaseUnits,8,2,1);
assert(max(abs(expected(:)-baselineCorrectedMean_Hz(:)))<1e-10, ...
    'Baseline-corrected time courses disagree with existing PSTH means.');
assert(all(isfinite(baselineCorrectedMean_Hz(:))) && all(isfinite(conditionChange_Hz(:))));
baselineRowOrder=base.populationHeatmapSettings.rowOrder;
assert(isequal(sort(baselineRowOrder(:)),(1:nBaseUnits)'));
baselineUnitIDs=base.unitIDs(baselineRowOrder);
assert(isequal(baselineUnitIDs,base.populationHeatmapSettings.unitOrder));
% A separate symmetric scale for each plot type, shared across both speeds.
timeLimit=max(abs(baselineCorrectedMean_Hz(:))); if timeLimit==0, timeLimit=1; end
conditionLimit=max(abs(conditionChange_Hz(:))); if conditionLimit==0, conditionLimit=1; end
blueWhiteRed=interp1([-1;0;1],[0.10 0.30 0.75;1 1 1;0.75 0.12 0.08],linspace(-1,1,257)');
baselineTickRows=unique([1:20:nBaseUnits nBaseUnits]);
heatmapDir=fullfile(outDir,'heatmaps'); if ~isfolder(heatmapDir), mkdir(heatmapDir); end
for v=1:numel(base.speeds_cm_s)
    fig=figure('Visible','off','Color','w','Position',[40 40 1550 1250]);
    layout=tiledlayout(4,2,'TileSpacing','compact','Padding','loose');
    for h=1:numel(base.headings_deg)
        ax=nexttile(h);
        matrix=reshape(baselineCorrectedMean_Hz(baselineRowOrder,h,v,:),nBaseUnits,nBaseBins);
        imagesc(ax,base.centers_s,1:nBaseUnits,matrix); hold(ax,'on');
        set(ax,'YDir','reverse'); colormap(ax,blueWhiteRed); clim(ax,[-timeLimit timeLimit]);
        xline(ax,0,'k-','LineWidth',1.0,'HandleVisibility','off');
        rows=base.trials.Heading_deg==base.headings_deg(h) & base.trials.Speed_cm_s==base.speeds_cm_s(v);
        xline(ax,mean(motionDurations_s(rows)),'k--','LineWidth',1.0,'HandleVisibility','off');
        xlim(ax,[base.edges_s(1) base.edges_s(end)]); ylim(ax,[0.5 nBaseUnits+0.5]);
        xticks(ax,-1:3); yticks(ax,baselineTickRows); yticklabels(ax,string(baselineUnitIDs(baselineTickRows)));
        xlabel(ax,'Time from motion onset (s)'); ylabel(ax,'Cluster ID (all 131 good units)');
        title(ax,sprintf('%d deg | %d cm/s | n = %d trials',base.headings_deg(h),base.speeds_cm_s(v),conditionRepeats(h,v)));
    end
    cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='Firing-rate change from trial baseline (Hz)';
    title(layout,sprintf('m002 | Baseline-subtracted population PSTHs | %d cm/s | Mouse facing 180 deg\nBaseline: last second before motion | 20 ms bins, no smoothing | Same motion-rate order in all panels',base.speeds_cm_s(v)));
    drawnow;
    exportgraphics(fig,fullfile(heatmapDir,sprintf('population_baseline_subtracted_%d_cm_s.png',base.speeds_cm_s(v))),'Resolution',150);
    close(fig);

    fig=figure('Visible','off','Color','w','Position',[60 60 1050 1350]);
    layout=tiledlayout(1,1,'Padding','loose'); ax=nexttile;
    matrix=conditionChange_Hz(baselineRowOrder,:,v);
    assert(isequal(size(matrix),[131 8]));
    imagesc(ax,1:numel(base.headings_deg),1:nBaseUnits,matrix);
    set(ax,'YDir','reverse'); colormap(ax,blueWhiteRed); clim(ax,[-conditionLimit conditionLimit]);
    xticks(ax,1:numel(base.headings_deg)); xticklabels(ax,string(base.headings_deg));
    matrixTicks=unique([1:10:nBaseUnits nBaseUnits]);
    yticks(ax,matrixTicks); yticklabels(ax,string(baselineUnitIDs(matrixTicks)));
    ylabel(ax,'Cluster ID (all 131 good units; same row order as time-course heatmaps)');
    xlabel(ax,'Stimulus heading (deg)');
    cb=colorbar(ax); cb.Label.String='Mean motion firing rate minus trial baseline (Hz)';
    title(layout,sprintf('m002 | Units x heading | %d cm/s | Mouse facing 180 deg\nMean change over the measured motion block | Trial baseline: [-1, 0) s | 30 repeats per heading',base.speeds_cm_s(v)));
    drawnow;
    exportgraphics(fig,fullfile(heatmapDir,sprintf('units_by_heading_baseline_subtracted_%d_cm_s.png',base.speeds_cm_s(v))),'Resolution',150);
    close(fig);
end
baselineAnalysis=struct('unitIDs',base.unitIDs,'headings_deg',base.headings_deg, ...
    'speeds_cm_s',base.speeds_cm_s,'baselineWindow_s',baselineWindow_s, ...
    'baselineTrialRate_Hz',baselineTrialRate_Hz,'motionTrialRate_Hz',motionTrialRate_Hz, ...
    'trialMotionChange_Hz',trialMotionChange_Hz,'motionDurations_s',motionDurations_s, ...
    'timeCourseMean_Hz',baselineCorrectedMean_Hz,'timeCourseSEM_Hz',baselineCorrectedSEM_Hz, ...
    'conditionBaseline_Hz',conditionBaseline_Hz,'conditionChange_Hz',conditionChange_Hz, ...
    'conditionChangeSEM_Hz',conditionChangeSEM_Hz,'conditionRepeats',conditionRepeats, ...
    'rowOrder',baselineRowOrder,'plotUnitIDs',baselineUnitIDs, ...
    'sortRule',base.populationHeatmapSettings.sortRule, ...
    'timeCourseColorLimits',[-timeLimit timeLimit],'conditionColorLimits',[-conditionLimit conditionLimit], ...
    'conditionSummary','mean across trials of (spikes/measured motion duration - that trial baseline Hz)', ...
    'normalization','none; changes in Hz','timeReference','session_local_adc_seconds');
save(fullfile(outDir,'motion_psths.mat'),'baselineAnalysis','-append');
fprintf('Baseline centering maximum absolute mean: %.9g Hz.\n',max(abs(zeroCheck(:))));
fprintf('Saved 2 baseline-subtracted time heatmaps and 2 units-by-heading matrices to %s\n',heatmapDir);
