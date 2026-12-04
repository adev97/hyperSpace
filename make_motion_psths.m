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
    if mod(u,20)==0 || u==nUnits, fprintf('Plotted unit %d / %d\n',u,nUnits); end
end
fprintf('Saved %d unit plots and motion_psths.mat to %s\n',nUnits,outDir);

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


function index=lowerBound(sorted,value)
% First element >= value; numel+1 if no such element.
lo=1; hi=numel(sorted)+1;
while lo<hi
    mid=floor((lo+hi)/2);
    if sorted(mid)<value, lo=mid+1; else, hi=mid; end
end
index=lo;
end

function [values,nValues]=readNpyNumeric(file,indices)
% Numeric NPY reader. Sparse indices are zero-based flat C-order offsets.
fid=fopen(file,'r','ieee-le'); assert(fid>=0,'Cannot read %s',file);
closer=onCleanup(@() fclose(fid));
magic=fread(fid,6,'*uint8')'; assert(isequal(magic,[147 uint8('NUMPY')]));
version=fread(fid,2,'*uint8');
if version(1)==1, len=fread(fid,1,'uint16');
elseif version(1)==2, len=fread(fid,1,'uint32');
else, error('Unsupported NPY version'); end
header=char(fread(fid,len,'*uint8')'); start=ftell(fid);
shape=regexp(header,'''shape'':\s*\(([^)]*)\)','tokens','once');
dims=sscanf(strrep(shape{1},',',' '),'%d'); nValues=prod(dims);
dtype=regexp(header,'''descr'':\s*''([^'']+)''','tokens','once'); dtype=dtype{1};
assert(ismember(dtype(1),'<|'),'Expected little-endian NPY data.');
switch dtype(2:end)
    case 'f8', precision='double'; width=8;
    case 'f4', precision='single'; width=4;
    case 'i8', precision='int64'; width=8;
    case 'i4', precision='int32'; width=4;
    case 'u8', precision='uint64'; width=8;
    case 'u4', precision='uint32'; width=4;
    case 'u1', precision='uint8'; width=1;
    case 'i1', precision='int8'; width=1;
    otherwise, error('Unsupported dtype %s',dtype);
end
if nargin<2
    values=fread(fid,nValues,[precision '=>double']); assert(numel(values)==nValues);
else
    assert(all(indices>=0 & indices<nValues & mod(indices,1)==0));
    values=zeros(numel(indices),1);
    for k=1:numel(indices)
        assert(fseek(fid,start+width*indices(k),'bof')==0);
        v=fread(fid,1,[precision '=>double']); assert(isscalar(v)); values(k)=v;
    end
end
end

function value=readNpzScalar(file,name)
% Read the few scalar metadata fields directly from the NPZ ZIP archive.
archive=java.util.zip.ZipFile(char(file)); cleanup=onCleanup(@() archive.close());
entry=archive.getEntry([char(name) '.npy']); assert(~isempty(entry));
stream=archive.getInputStream(entry); streamCleanup=onCleanup(@() stream.close());
% InputStream.read() is supported by the Java 8 runtime in older MATLAB.
% These scalar metadata entries are small; read() returns unsigned bytes.
nBytes=double(entry.getSize()); assert(nBytes>=0 && nBytes<1000000);
bytes=zeros(1,nBytes,'uint8');
for k=1:nBytes
    byte=stream.read(); assert(byte>=0,'Unexpected end of ZIP entry.');
    bytes(k)=uint8(byte);
end
assert(isequal(bytes(1:6),[147 uint8('NUMPY')]) && bytes(7)==1);
len=double(bytes(9))+256*double(bytes(10)); header=char(bytes(11:10+len));
data=bytes(11+len:end);
dtype=regexp(header,'''descr'':\s*''([^'']+)''','tokens','once'); dtype=dtype{1};
if startsWith(dtype,'<U')
    text=char(typecast(data,'uint32')); value=string(text(text~=0));
elseif strcmp(dtype,'<f8'), value=typecast(data,'double');
elseif strcmp(dtype,'<i4'), value=double(typecast(data,'int32'));
elseif strcmp(dtype,'<i8'), value=double(typecast(data,'int64'));
else, error('Unsupported metadata dtype %s',dtype); end
assert(isscalar(value),'Expected scalar session metadata.');
end




