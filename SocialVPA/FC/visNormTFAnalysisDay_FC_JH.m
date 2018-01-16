% This script merges data that contains multiple recording files in a day.
% The script also calculates and plot pre-tone normalized power and
% coherence values with group plotting.

%% Housekeeping
clearvars; close all force;
clc
info_VPA_RC   % load all background info (filenames, etc)

%% Parameters
foi = 1.5:0.5:100;   % freqs from 0.75-150 Hz progressing up by 20% each
tapsmofrq = foi/5;             % smooth each band by +/- 20%
for f = find(tapsmofrq < 0.5)   % don't care about narrower bands than this
    tapsmofrq(f) = 0.5;           % keeps time windows under 4 seconds
end
t_ftimwin = 2./tapsmofrq;         % for 3 tapers (K=3), T=2/W
toi = -4:min(t_ftimwin)/2:12;    % time windows overlap by at least 50%

day = 1:9;

toiBaseline = find(toi < -0.5 & toi > -1);

highfoi2plot = find(foi <110 & foi > 30);
lowfoi2plot = find(foi <40 & foi > 1.5);

%% Preallocation
NAcPowAllBL = NaN(size(ratT,1),numel(phases),numel(foi));
BLAPowAllBL = NaN(size(ratT,1),numel(phases),numel(foi));
CohAllBL = NaN(size(ratT,1),numel(phases),numel(foi));

NAcPowAllNorm = NaN(size(ratT,1),numel(phases),numel(foi),numel(toi));
BLAPowAllNorm = NaN(size(ratT,1),numel(phases),numel(foi),numel(toi));
CohAllNorm = NaN(size(ratT,1),numel(phases),numel(foi),numel(toi));

%% calculate normalized power and coherence
inputfile = [datafolder 'FullData' filesep 'FC' filesep 'FullTFanalysis.mat'];
outputfile = [datafolder 'FullData' filesep 'FC' filesep 'FullTFanalysisNorm.mat'];

load(inputfile)

for ii = 1:size(ratT,1)
    for jj = 1:numel(phases)
        NAcPowAllBL(ii,jj,:) = nanmean(NAcPowAll(ii,jj,:,toiBaseline),4);
        BLAPowAllBL(ii,jj,:) = nanmean(BLAPowAll(ii,jj,:,toiBaseline),4);
        CohAllBL(ii,jj,:) = nanmean(CohAll(ii,jj,:,toiBaseline),4);
        for kk = 1:numel(foi)
        NAcPowAllNorm(ii,jj,kk,:) = NAcPowAll(ii,jj,kk,:)./(NAcPowAllBL(ii,jj,kk));
        BLAPowAllNorm(ii,jj,kk,:) = BLAPowAll(ii,jj,kk,:)./(BLAPowAllBL(ii,jj,kk));
        CohAllNorm(ii,jj,kk,:) = CohAll(ii,jj,kk,:) - (CohAllBL(ii,jj,kk));
        end
    end
end

save(outputfile, 'NAcPowAllBL','BLAPowAllBL','CohAllBL' ...
    ,'NAcPowAllNorm','BLAPowAllNorm','CohAllNorm')

NAcBLAvg = squeeze(nanmean(NAcPowAllBL,1));
imagesc(NAcBLAvg(:,1:20))

BLABLAvg = squeeze(nanmean(BLAPowAllBL,1));
imagesc(BLABLAvg(:,1:20))

CohBLAvg = squeeze(nanmean(CohAllBL,1));
imagesc(CohBLAvg(:,1:20)')
axis xy