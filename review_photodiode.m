% Review RF-cleaned ADC3, summarize durations, and compare stimulus starts.
repoDir=fileparts(mfilename('fullpath')); addpath(repoDir);
% Session settings: mouse faces 180 degrees; retain original heading labels.
mouseFacingDeg=180;
dayDir='R:\Basic_Sciences\Phys\SenzaiLab\Aparna\Data_by_mouse\m002\small-spread-neuropixel-config\2026-09-25';
recordingDir=fullfile(dayDir,'20260925_HeadFixed-360-withStarsMoving', ...
    'AD_2026-09-25_16-27-26','Record Node 102','experiment1','recording1');
stimFile=fullfile(dayDir,'20260925_HeadFixed-360-withStarsMoving', ...
    '20260925_171551_hyperspace_protocol_1_m002.mat');
threshold=2000; maxLowGapSamples=300; maxHighBurstSamples=300;
% From reviewed raw/cleaned trace: runs 1:3 are setup, 4:963 are trials.
firstTrialRun=4; numberOfTrials=480;
outDir=fullfile(repoDir,'results','m002_20260925','photodiode');
if ~isfolder(outDir), mkdir(outDir); end
metadata=jsondecode(fileread(fullfile(recordingDir,'structure.oebin')));
streams=metadata.continuous; if isstruct(streams), streams=num2cell(streams); end
streamIndex=find(cellfun(@(x) any(string({x.channels.channel_name})=="ADC3"),streams));
assert(isscalar(streamIndex)); adc=streams{streamIndex};
ch=find(string({adc.channels.channel_name})=="ADC3");
assert(ch==4,'Expected ADC3 to be the fourth stored ADC channel.');
fs=adc.sample_rate;
rawFile=fullfile(recordingDir,'continuous',adc.folder_name,'continuous.dat');
info=dir(rawFile); nSamples=info.bytes/(2*adc.num_channels);
assert(mod(nSamples,1)==0);
duration=nSamples/fs;
fprintf('ADC3 cleanup: >%d counts; internal gaps/bursts <=300 samples (%.6f ms).\n',threshold,300/fs*1000);
% Build a single full-recording mask before cleanup, avoiding chunk seams.
rawHigh=false(nSamples,1); fid=fopen(rawFile,'r','ieee-le'); assert(fid>=0);
closer=onCleanup(@() fclose(fid)); offset=0;
% The overview includes every sample; read chunks aligned to 50 ms bins.
stride=round(fs*0.05); blockSize=stride*1000;
envelope=zeros(ceil(nSamples/stride),3); pos=0;
while offset<nSamples
    block=fread(fid,[adc.num_channels min(blockSize,nSamples-offset)],'*int16');
    n=size(block,2); assert(n>0);
    rawHigh(offset+(1:n))=block(ch,:)>threshold;
    v=double(block(ch,:))'; starts=(1:stride:n)'; nb=numel(starts);
    padded=[v;nan(mod(-n,stride),1)]; bins=reshape(padded,stride,[]);
    envelope(pos+(1:nb),:)=[(offset+starts-1)/fs ...
        min(bins,[],1,'omitnan')' max(bins,[],1,'omitnan')'];
    pos=pos+nb;
    offset=offset+n;
end
envelope=envelope(1:pos,:);
% Keep raw samples only for the two detail views, read directly from source.
detailStart=floor(23*fs); detailStop=ceil(31*fs);
assert(detailStop<=nSamples,'Detail windows lie outside this recording.');
assert(fseek(fid,detailStart*2*adc.num_channels,'bof')==0);
block=fread(fid,[adc.num_channels detailStop-detailStart],'*int16');
raw=struct('time_s',(detailStart+(0:size(block,2)-1))'/fs,'rawCounts',block(ch,:)');
clear closer block
rawTransitionCount=nnz(rawHigh(2:end)~=rawHigh(1:end-1));
[afterLowFill,filledLowGaps]=fill_short_gaps_rf(rawHigh,maxLowGapSamples);
lowFilledTransitionCount=nnz(afterLowFill(2:end)~=afterLowFill(1:end-1));
[inverseClean,removedHighBursts]=fill_short_gaps_rf(~afterLowFill,maxHighBurstSamples);
cleanHigh=~inverseClean; clear inverseClean
cleanTransitionCount=nnz(cleanHigh(2:end)~=cleanHigh(1:end-1));
fprintf('Transitions: raw %d -> low-gap-filled %d -> cleaned %d\n', ...
    rawTransitionCount,lowFilledTransitionCount,cleanTransitionCount);
fprintf('Filled %d LOW gaps (%d samples); removed %d HIGH bursts (%d samples).\n', ...
    height(filledLowGaps),sum(filledLowGaps.LengthSamples),height(removedHighBursts),sum(removedHighBursts.LengthSamples));
if ~isempty(filledLowGaps)
    fprintf('Filled LOW gap length min/median/max: %g / %g / %g samples\n', ...
        min(filledLowGaps.LengthSamples),median(filledLowGaps.LengthSamples),max(filledLowGaps.LengthSamples));
end
% Save an auditable mask and edits, without assigning stimulus meanings.
headingConvention='Original logged stimulus headings in degrees; no rotation applied';
timeReference='Preview only: zero-based ADC sample index / metadata sampling rate';
save(fullfile(outDir,'photodiode_review.mat'),'cleanHigh','filledLowGaps', ...
    'removedHighBursts','fs','threshold','maxLowGapSamples','maxHighBurstSamples', ...
    'rawTransitionCount','lowFilledTransitionCount','cleanTransitionCount', ...
    'mouseFacingDeg','headingConvention','timeReference','rawFile','envelope','raw','-v7.3');
%% Trial period duration statistics (no stimulus-log matching)
% Select the complete reviewed train, never filter runs by their duration.
boundaries=[1;find(cleanHigh(2:end)~=cleanHigh(1:end-1))+1;numel(cleanHigh)+1];
periodRuns=table((1:numel(boundaries)-1)',cleanHigh(boundaries(1:end-1)), ...
    (boundaries(1:end-1)-1)/fs,diff(boundaries)/fs, ...
    'VariableNames',{'Run','High','Start_s','Duration_s'});
trialRows=(firstTrialRun:firstTrialRun+2*numberOfTrials-1)';
assert(trialRows(1)>1 && trialRows(end)<height(periodRuns),'Trial train must have measured boundaries.');
expectedHigh=repmat([true;false],numberOfTrials,1);
assert(isequal(periodRuns.High(trialRows),expectedHigh),'Trial runs do not alternate HIGH then LOW.');
periodRuns.IsTrial=false(height(periodRuns),1); periodRuns.IsTrial(trialRows)=true;
highDurations=periodRuns.Duration_s(trialRows(1:2:end));
lowDurations=periodRuns.Duration_s(trialRows(2:2:end));
periodSummary=table(["HIGH";"LOW"],[numberOfTrials;numberOfTrials],[4;2], ...
    [mean(highDurations);mean(lowDurations)], ...
    [std(highDurations,0);std(lowDurations,0)], ...
    [min(highDurations);min(lowDurations)],[max(highDurations);max(lowDurations)], ...
    'VariableNames',{'State','Count','Expected_s','Mean_s','SampleSD_s','Min_s','Max_s'});
periodSummary.MeanMinusExpected_ms=1000*(periodSummary.Mean_s-periodSummary.Expected_s);
fprintf('\nTrial durations from sample counts / %.4f Hz (sample SD, N-1):\n',fs);
disp(periodSummary);
fprintf('Trial train: %.6f to %.6f s. All %d HIGH/LOW pairs included.\n', ...
    periodRuns.Start_s(trialRows(1)), ...
    periodRuns.Start_s(trialRows(end))+periodRuns.Duration_s(trialRows(end)),numberOfTrials);
save(fullfile(outDir,'photodiode_review.mat'),'periodRuns','periodSummary', ...
    'firstTrialRun','numberOfTrials','-append');
%% Review plots
% Overview plus raw-sample detail, paired with the corresponding digital state.
fig=figure('Visible','off','Color','w','Position',[30 30 1600 1100]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
nexttile; plot(envelope(:,1),envelope(:,2:3),'Color',[0.2 0.4 0.7]);
hold on; yline(threshold,'--','2000 counts'); xlim([0 duration]);
ylabel('ADC3 raw counts'); title('Full recording: raw 50 ms min/max envelope'); grid on;
nexttile;
changes=find(cleanHigh(2:end)~=cleanHigh(1:end-1))+1;
ix=[1;changes;nSamples];
stairs((ix-1)/fs,double(cleanHigh(ix)),'k'); xlim([0 duration]);
ylim([-0.15 1.15]); yticks([0 1]); ylabel('Clean HIGH/LOW'); title('Full recording: cleaned digital signal'); grid on;
windows=[23 31;25 25.1];
for k=1:2
    keep=raw.time_s>=windows(k,1) & raw.time_s<=windows(k,2);
    t=raw.time_s(keep); counts=raw.rawCounts(keep);
    indices=round(t*fs)+1;
    nexttile; plot(t,counts,'Color',[0.2 0.4 0.7]); hold on;
    yline(threshold,'--','2000 counts'); xlim(windows(k,:)); ylim([-500 17000]);
    ylabel('ADC3 raw counts'); title(sprintf('Raw samples: %.3f to %.3f s',windows(k,:))); grid on;
    nexttile; stairs(t,double(rawHigh(indices)),'Color',[0.65 0.65 0.65]); hold on;
    stairs(t,double(cleanHigh(indices)),'Color',[0.85 0.25 0.1],'LineWidth',1.5);
    xlim(windows(k,:)); ylim([-0.15 1.15]); yticks([0 1]); ylabel('Digital HIGH/LOW');
    legend('Threshold only','RF cleanup','Location','best'); title('Raw threshold state versus cleaned state'); grid on;
end
for k=1:6
    ax=nexttile(k); xlabel(ax,'Elapsed nominal ADC time (s)');
end
sgtitle('ADC3 cleanup preview | Internal LOW gaps and HIGH bursts <=300 samples | No motion matching');
exportgraphics(fig,fullfile(outDir,'photodiode_review.png'),'Resolution',160); close(fig);
fprintf('Saved cleanup preview to %s\n',outDir);
%% Compare stimulus starts against measured photodiode transitions
stim=load(stimFile,'meta','trials'); phases=stim.meta.displayLog.phases;
assert(strcmp(stim.meta.savedAfterStatus,'completed') && all(phases.Completed));
assert(~phases.OpticalOnsetEdgeExpected(1) && all(phases.OpticalOnsetEdgeExpected(2:end)));
assert(height(phases)==1+2*numberOfTrials);
% Read actual recorded timestamps at all cleaned boundaries. Initial black
% has no marked onset; match phases 2:end and the measured terminal edge.
allBoundarySamples=round(periodRuns.Start_s*fs);
streamDir=fileparts(rawFile);
recordedTimes=readNpyLandmarks(fullfile(streamDir,'timestamps.npy'), ...
    [allBoundarySamples;nSamples-1],nSamples);
adcRunStarts=recordedTimes(1:end-1)-recordedTimes(1);
assert(all(diff(recordedTimes)>0),'Timestamps not increasing at checked landmarks.');
sampleNumbers=readNpyLandmarks(fullfile(streamDir,'sample_numbers.npy'), ...
    [allBoundarySamples;nSamples-1],nSamples);
assert(isequal(sampleNumbers-sampleNumbers(1),[allBoundarySamples;nSamples-1]), ...
    'ADC sample counter gaps detected at checked landmarks.');
displayStarts=[phases.OnsetPTB_s(2:end);stim.meta.displayLog.terminal.OnsetPTB_s];
relativeDisplay=displayStarts-displayStarts(1);
commandedHigh=logical([phases.PhotodiodeValue(2:end);stim.meta.displayLog.terminal.PhotodiodeValue]);
nEvents=numel(displayStarts); design=[ones(nEvents,1) relativeDisplay];
assert(all(diff(displayStarts)>0));
% Search all consecutive complete sequences, without deleting/inserting edges.
candidateFirstRuns=[];
for first=2:height(periodRuns)-nEvents+1
    ii=(first:first+nEvents-1)';
    if ~isequal(periodRuns.High(ii),commandedHigh), continue; end
    observed=adcRunStarts(ii); coef=design\observed;
    error_s=observed-design*coef;
    if abs(coef(2)-1)<0.001 && max(abs(error_s))<0.002 && ...
            max(abs(diff(observed)-coef(2)*diff(displayStarts)))<0.003
        candidateFirstRuns(end+1,1)=first; %#ok<SAGROW>
    end
end
assert(numel(candidateFirstRuns)==1,'Expected one unique complete match; found %d.',numel(candidateFirstRuns));
matchedRuns=(candidateFirstRuns:candidateFirstRuns+nEvents-1)';
assert(matchedRuns(1)==firstTrialRun,'Log match disagrees with reviewed trial start.');
observed=adcRunStarts(matchedRuns); coef=design\observed;
residual_s=observed-design*coef;
stimulusEvents=table([phases.PhaseID(2:end);NaN],[phases.TrialID(2:end);NaN], ...
    [string(phases.Mode(2:end));"terminal"],matchedRuns, ...
    allBoundarySamples(matchedRuns),displayStarts,observed,commandedHigh, ...
    1000*residual_s,'VariableNames',{'PhaseID','TrialID','Mode','CleanRun', ...
    'SampleZeroBased','DisplayPTB_s','ADCElapsed_s','MeasuredHigh','FitResidual_ms'});
clockComparison=struct('timeReference','recorded ADC timestamp minus first ADC timestamp', ...
    'displayOriginPTB_s',displayStarts(1),'adcAtDisplayOrigin_s',coef(1), ...
    'adcSecondsPerDisplaySecond',coef(2),'driftPPM',(coef(2)-1)*1e6, ...
    'maxAbsResidual_ms',1000*max(abs(residual_s)), ...
    'rmsResidual_ms',1000*sqrt(mean(residual_s.^2)), ...
    'maxAbsIntervalResidual_ms',1000*max(abs(diff(observed)-coef(2)*diff(displayStarts))), ...
    'timestampCheck','Checked cleaned boundary landmarks and final sample; not every timestamp');
% The unknown clock offset includes any constant optical latency. A good fit
% verifies correspondence, but does not independently measure that latency.
matchedTrials=struct2table(stim.trials);
[ok,stationaryRows]=ismember(matchedTrials.StationaryPhaseID,stimulusEvents.PhaseID); assert(all(ok));
[ok,motionRows]=ismember(matchedTrials.MovementPhaseID,stimulusEvents.PhaseID); assert(all(ok));
assert(all(stimulusEvents.Mode(stationaryRows)=="stationary") && all(stimulusEvents.Mode(motionRows)=="move"));
assert(all(periodRuns.High(matchedRuns)==commandedHigh));
matchedTrials.StationaryOnsetADC_s=observed(stationaryRows);
matchedTrials.MotionOnsetADC_s=observed(motionRows);
matchedTrials.MotionOffsetADC_s=observed(motionRows+1);
matchedTrials.MouseFacing_deg=repmat(mouseFacingDeg,height(matchedTrials),1);
save(fullfile(outDir,'photodiode_review.mat'),'stimFile','stimulusEvents', ...
    'clockComparison','matchedTrials','-append');
fprintf('\nUnique match: %d phase starts plus terminal; %d motion starts.\n',nEvents-1,height(matchedTrials));
fprintf('First stationary %.9f s; first motion %.9f s; last motion offset %.9f ADC s.\n', ...
    observed(1),matchedTrials.MotionOnsetADC_s(1),matchedTrials.MotionOffsetADC_s(end));
fprintf('Clock drift %.3f ppm; max residual %.6f ms; RMS %.6f ms; max interval residual %.6f ms.\n', ...
    clockComparison.driftPPM,clockComparison.maxAbsResidual_ms,clockComparison.rmsResidual_ms, ...
    clockComparison.maxAbsIntervalResidual_ms);
disp(stimulusEvents(1:5,:));
fig=figure('Visible','off','Color','w','Position',[50 50 1400 900]);
tiledlayout(3,1,'TileSpacing','compact');
nexttile; plot(adcRunStarts-adcRunStarts(matchedRuns(1)),double(periodRuns.High),'k.'); hold on;
% Plot sparse states as a proper step trace across the first few trials.
stairs(adcRunStarts-observed(1),double(periodRuns.High),'Color',[0.2 0.4 0.7]);
for j=1:6
    xline((design(j,:)*coef)-observed(1),'--','Color',[0.85 0.25 0.1]);
end
xlim([-1 17]); ylim([-0.15 1.15]); yticks([0 1]); ylabel('Measured HIGH/LOW');
xlabel('Time since first stationary start (ADC s)'); title('Clean photodiode; dashed lines = logged starts mapped onto ADC clock'); grid on;
nexttile; hold on;
for mode=["stationary","move","terminal"]
    ii=stimulusEvents.Mode==mode;
    plot((observed(ii)-observed(1))/60,1000*residual_s(ii),'.','DisplayName',mode);
end
yline(0,'k:'); xlabel('Time since first stationary start (min)'); ylabel('ADC minus fitted log (ms)');
legend('Location','best'); title('All phase starts and terminal edge; clock offset and drift fitted'); grid on;
nexttile; plot(1:nEvents-1,1000*(diff(observed)-coef(2)*diff(displayStarts)),'.'); yline(0,'k:');
xlabel('Phase interval'); ylabel('ADC minus scaled log interval (ms)'); title('Agreement of individual phase durations'); grid on;
exportgraphics(fig,fullfile(outDir,'stimulus_start_comparison.png'),'Resolution',160); close(fig);

function values=readNpyLandmarks(file,indices,nExpected)
% Sparse reads of little-endian float64/int64 NPY vectors, no dependencies.
fid=fopen(file,'r','ieee-le'); assert(fid>=0,'Cannot open %s',file);
closer=onCleanup(@() fclose(fid));
magic=fread(fid,6,'*uint8')'; assert(isequal(magic,[147 uint8('NUMPY')]));
version=fread(fid,2,'*uint8');
if version(1)==1, len=fread(fid,1,'uint16');
elseif version(1)==2, len=fread(fid,1,'uint32');
else, error('Unsupported NPY version'); end
header=char(fread(fid,len,'*uint8')'); dataStart=ftell(fid);
assert(contains(header,"'fortran_order': False"));
shape=regexp(header,'''shape'':\s*\(([^)]*)\)','tokens','once');
dims=sscanf(strrep(shape{1},',',' '),'%d'); assert(prod(dims)==nExpected && sum(dims>1)<=1);
if contains(header,"'<f8'"), precision='double=>double';
elseif contains(header,"'<i8'"), precision='int64=>double';
else, error('Expected little-endian float64/int64 vector: %s',header); end
values=zeros(numel(indices),1);
for j=1:numel(indices)
    assert(indices(j)>=0 && indices(j)<nExpected && mod(indices(j),1)==0);
    assert(fseek(fid,dataStart+8*indices(j),'bof')==0);
    v=fread(fid,1,precision); assert(isscalar(v) && isfinite(v)); values(j)=v;
end
end
