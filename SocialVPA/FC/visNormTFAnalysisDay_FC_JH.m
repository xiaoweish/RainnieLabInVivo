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
foi2plot = {lowfoi2plot;highfoi2plot};
foiLabel = {'low';'high'};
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

%% plot normalized power and coherence for individual rats

% double check how to normalize power and coherence before proceed
% for power, decible conversion -> division or the other way
for ii = 1:size(ratT,1)
    for jj = 1:numel(phases)
        for kk = 1:2 % high and low frequency bands
            figure(1)
            clf
            imagesc(squeeze(squeeze(NAcPowAllNorm(ii,jj,foi2plot{kk},:))),'YData', foi(foi2plot{kk}), 'XData', toi)
            axis xy
            ylabel('Frequency (Hz)')
            xlabel('seconds')
            title([ratT.groups{ii} 'Rat # ' int2str(ratT{ii,1}) ' NAc Power ' phases{jj} ', pretone-normalized'])
            colormap jet
            colorbar
            caxis([0 2]);
            hcol = colorbar;
            hcol.Label.String = 'dB';
            set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
            print([figurefolder ratT.groups{ii} foiLabel{kk} 'Freq_NAcPow' int2str(ratT{ii,1}) '_D' int2str(jj)],'-dpng');
            
            figure(2)
            clf
            imagesc(squeeze(squeeze(BLAPowAllNorm(ii,jj,foi2plot{kk},:))),'YData', foi(foi2plot{kk}), 'XData', toi)
            axis xy
            ylabel('Frequency (Hz)')
            xlabel('seconds')
            title([ratT.groups{ii} 'Rat # ' int2str(ratT{ii,1}) ' BLA Power ' phases{jj} ', pretone-normalized'])
            colormap jet
            colorbar
            caxis([-1 1]);
            hcol = colorbar;
            hcol.Label.String = 'dB';
            set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
            print([figurefolder ratT.groups{ii} foiLabel{kk} 'Freq_BLAPow' int2str(ratT{ii,1}) '_D' int2str(jj)],'-dpng');
            
            figure(3)
            clf
            imagesc(squeeze(squeeze(CohAllNorm(ii,jj,foi2plot{kk},:))),'YData', foi(foi2plot{kk}), 'XData', toi)
            axis xy
            ylabel('Frequency (Hz)')
            xlabel('seconds')
            title([ratT.groups{ii} 'Rat # ' int2str(ratT{ii,1}) ' BLA Power ' phases{jj} ', pretone-normalized'])
            colormap jet
            colorbar
            caxis([-0.2 0.2]);
            set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
            print([figurefolder ratT.groups{ii} foiLabel{kk} 'Freq_BLAPow' int2str(ratT{ii,1}) '_D' int2str(jj)],'-dpng');
        end
    end
end
%% plot baseline power and coherence for individual rats

%% group analysis
 VPABLAPowNorm = NaN(VPAsize, numel(foi),numel(toi));
    VPANAcPowNorm = NaN(VPAsize, numel(foi),numel(toi));
    VPACohNorm = NaN(VPAsize, numel(foi),numel(toi));
    
    SALBLAPowNorm = NaN(SALsize, numel(foi),numel(toi));
    SALNAcPowNorm = NaN(SALsize, numel(foi),numel(toi));
    SALCohNorm = NaN(SALsize, numel(foi),numel(toi));


for bb = 1:numel(days)
    
   
    
    for rr = 1:size(ratT,1)
        gr = ratT{rr,9};
        
        inputfile = [datafolder 'FullData' filesep 'FC' filesep 'SpecCoherograms_' ...
            int2str(ratT.ratnums(rr)) '-4to12_linScale_D' int2str(day(bb)) '.mat'];
        load(inputfile)
        
        % calculate coherence
        freq.coherence      = NaN(size(freq.crsspctrm));
        freq.coherence(1,:,:) = abs(freq.crsspctrm(1,:,:)./ ...
            sqrt(freq.powspctrm(1,:,:).* ...
            freq.powspctrm(2,:,:)));
        
        
        % reorganize data to new structure
        if strcmp(gr, 'VPA') ==1
            grID = sum(VPAInd(1:rr));
            outputfileVPA = [datafolder 'FullData' filesep 'FC' filesep 'SpecCoherograms_' ...
                'VPA_D' int2str(days(bb)) '.mat'];
            VPAPow(grID,:,:,:) = freq.powspctrm;
            VPAPowbaseline(bb,grID,:,:) = nanmean(freq.powspctrm(:,:,toiBaseline),3);
            VPACoh(grID,:,:) = squeeze(freq.coherence);
            VPACohbaseline(bb,grID,:) = nanmean(squeeze(freq.coherence(:,:,toiBaseline)),2);
            
        elseif strcmp(gr, 'Saline') ==1
            grID = sum(SALInd(1:rr));
            outputfileSAL = [datafolder 'FullData' filesep 'FC' filesep 'SpecCoherograms_' ...
                'SAL_D' int2str(days(bb)) '.mat'];
            SALPow(grID,:,:,:) = freq.powspctrm;
            SALPowbaseline(bb,grID,:,:) = nanmean(freq.powspctrm(:,:,toiBaseline),3);
            SALCoh(grID,:,:) = squeeze(freq.coherence);
            SALCohbaseline(bb,grID,:) = nanmean(squeeze(freq.coherence(:,:,toiBaseline)),2);
            
        end
        clear freq
    end
    
    save(outputfileVPA, 'VPAPow','VPAPowbaseline','VPACoh','VPACohbaseline')
    save(outputfileSAL, 'SALPow','SALPowbaseline','SALCoh','SALCohbaseline')
    
    VPAPowNorm = NaN(size(VPAPow,1),size(VPAPow,2),size(VPAPow,3),size(VPAPow,4));
    SALPowNorm = NaN(size(SALPow,1),size(SALPow,2),size(SALPow,3),size(SALPow,4));
    VPACohNorm = NaN(size(VPACoh,1),size(VPACoh,2),size(VPACoh,3));
    SALCohNorm = NaN(size(SALCoh,1),size(SALCoh,2),size(SALCoh,3));
    
    for rr = 1:size(VPAPow,1)
        for ff = 1:size(VPAPow,3)
            for rgn = 1:size(VPAPow,2)
                VPAPowNorm(rr,rgn,ff,:) = VPAPow(rr,rgn,ff,:)./squeeze(VPAPowbaseline(bb,rr,rgn,ff));
            end
            VPACohNorm(rr,ff,:) = VPACoh(rr,ff,:) - squeeze(VPACohbaseline(bb,rr,ff));
        end
    end
    
    for rr = 1:size(SALPow,1)
        for ff = 1:size(SALPow,3)
            for rgn = 1:size(SALPow,2)
                SALPowNorm(rr,rgn,ff,:) = SALPow(rr,rgn,ff,:)./squeeze(SALPowbaseline(bb,rr,rgn,ff));
            end
            SALCohNorm(rr,ff,:) = SALCoh(rr,ff,:) - squeeze(SALCohbaseline(bb,rr,ff));
        end
    end
    % converting power to dB
    VPAPowNorm = 10.*log10(VPAPowNorm);
    VPAPow = 10.*log10(VPAPow);
    SALPowNorm = 10.*log10(SALPowNorm);
    SALPow = 10.*log10(SALPow);
    
    VPAPowNormTheta(:,:,bb) = nanmean(nanmean(VPAPowNorm(:,:,foiTheta(1):foiTheta(end),toiTone(1):toiTone(end)),4),3);
    VPAPowNormBeta(:,:,bb) = nanmean(nanmean(VPAPowNorm(:,:,foiBeta(1):foiBeta(end),toiTone(1):toiTone(end)),4),3);
    VPAPowNormGamma(:,:,bb) = nanmean(nanmean(VPAPowNorm(:,:,foiGamma(1):foiGamma(end),toiTone(1):toiTone(end)),4),3);
    SALPowNormTheta(:,:,bb) = nanmean(nanmean(SALPowNorm(:,:,foiTheta(1):foiTheta(end),toiTone(1):toiTone(end)),4),3);
    SALPowNormBeta(:,:,bb) = nanmean(nanmean(SALPowNorm(:,:,foiBeta(1):foiBeta(end),toiTone(1):toiTone(end)),4),3);
    SALPowNormGamma(:,:,bb) = nanmean(nanmean(SALPowNorm(:,:,foiGamma(1):foiGamma(end),toiTone(1):toiTone(end)),4),3);
    
    VPACohTheta(:,bb) = nanmean(nanmean(VPACohNorm(:,foiTheta(1):foiTheta(end),toiTone(1):toiTone(end)),3),2);
    VPACohBeta(:,bb) = nanmean(nanmean(VPACohNorm(:,foiBeta(1):foiBeta(end),toiTone(1):toiTone(end)),3),2);
    VPACohGamma(:,bb) = nanmean(nanmean(VPACohNorm(:,foiGamma(1):foiGamma(end),toiTone(1):toiTone(end)),3),2);
    SALCohTheta(:,bb) = nanmean(nanmean(SALCohNorm(:,foiTheta(1):foiTheta(end),toiTone(1):toiTone(end)),3),2);
    SALCohBeta(:,bb) = nanmean(nanmean(SALCohNorm(:,foiBeta(1):foiBeta(end),toiTone(1):toiTone(end)),3),2);
    SALCohGamma(:,bb) = nanmean(nanmean(SALCohNorm(:,foiGamma(1):foiGamma(end),toiTone(1):toiTone(end)),3),2);
    
    VPAPowAvg = squeeze(nanmean(VPAPow,1));
    VPAPowNormAvg = squeeze(nanmean(VPAPowNorm,1));
    VPACohAvg = squeeze(nanmean(VPACoh,1));
    VPACohNormAvg = squeeze(nanmean(VPACohNorm,1));
    
    SALPowAvg = squeeze(nanmean(SALPow,1));
    SALPowNormAvg = squeeze(nanmean(SALPowNorm,1));
    SALCohAvg = squeeze(nanmean(SALCoh,1));
    SALCohNormAvg = squeeze(nanmean(SALCohNorm,1));
    
    for rr = 1:size(SALPow,1)
    figure(1)
    clf
    imagesc(squeeze(squeeze(SALPow(rr,1,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(squeeze(SALPow(rr,2,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(squeeze(SALPowNorm(rr,1,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_R' int2str(rr) 'NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(squeeze(SALPowNorm(rr,2,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_R' int2str(rr) 'BLANorm_Day ' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(squeeze(SALCoh(rr,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL R' int2str(rr) ' NAc-BLA coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_R' int2str(rr) 'coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(squeeze(SALCohNorm(rr,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL R' int2str(rr) ' NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_R' int2str(rr) 'coherenceNorm_day_' int2str(days(bb))],'-dpng');
    end
    
    for rr = 1:size(VPAPow,1)
    figure(1)
    clf
    imagesc(squeeze(squeeze(VPAPow(rr,1,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(squeeze(VPAPow(rr,2,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(squeeze(VPAPowNorm(rr,1,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_R' int2str(rr) 'NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(squeeze(VPAPowNorm(rr,2,lowfoi2plot,:))),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_R' int2str(rr) 'BLANorm_Day ' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(squeeze(VPACoh(rr,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA R' int2str(rr) ' NAc-BLA coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_R' int2str(rr) 'coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(squeeze(VPACohNorm(rr,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA R' int2str(rr) ' NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_R' int2str(rr) 'coherenceNorm_day_' int2str(days(bb))],'-dpng');
    end
    %% plot high freq gfor individual rats
    for rr = 1:size(SALPow,1)
    figure(1)
    clf
    imagesc(squeeze(squeeze(SALPow(rr,1,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(squeeze(SALPow(rr,2,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(squeeze(SALPowNorm(rr,1,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_R' int2str(rr) 'NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(squeeze(SALPowNorm(rr,2,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_R' int2str(rr) 'BLANorm_Day ' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(squeeze(SALCoh(rr,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL R' int2str(rr) ' NAc-BLA coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_R' int2str(rr) 'coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(squeeze(SALCohNorm(rr,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL R' int2str(rr) ' NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_R' int2str(rr) 'coherenceNorm_day_' int2str(days(bb))],'-dpng');
    end
    
    for rr = 1:size(VPAPow,1)
    figure(1)
    clf
    imagesc(squeeze(squeeze(VPAPow(rr,1,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(squeeze(VPAPow(rr,2,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_R' int2str(rr) '_NAc_D' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(squeeze(VPAPowNorm(rr,1,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_R' int2str(rr) 'NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(squeeze(VPAPowNorm(rr,2,foi2plot,:))),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA Rat # ' int2str(rr) ' BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_R' int2str(rr) 'BLANorm_Day ' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(squeeze(VPACoh(rr,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA R' int2str(rr) ' NAc-BLA coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_R' int2str(rr) 'coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(squeeze(VPACohNorm(rr,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA R' int2str(rr) ' NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_R' int2str(rr) 'coherenceNorm_day_' int2str(days(bb))],'-dpng');
    end
    
    
    figure(1)
    clf
    imagesc(squeeze(VPAPowAvg(1,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep  'VPA_NAc_D_' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(VPAPowAvg(2,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_BLA_D_' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(VPAPowNormAvg(1,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(VPAPowNormAvg(2,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_BLANorm_day_' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(VPACohAvg(foi2plot,:),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(VPACohNormAvg(foi2plot,:),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_coherenceNorm_day_' int2str(days(bb))],'-dpng');
    
    
    VPACohAvg(VPACohAvg<0.6) = 0;
    figure(7)
    clf
    imagesc(VPACohAvg(foi2plot,:),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA masked coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0.4 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'VPA_coherenceMsk_day_' int2str(days(bb))],'-dpng');
    
    figure(1)
    clf
    imagesc(squeeze(SALPowAvg(1,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_NAc_day_' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(SALPowAvg(2,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_BLA_day_' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(SALPowNormAvg(1,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(SALPowNormAvg(2,foi2plot,:)),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_BLANorm_Day ' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(SALCohAvg(foi2plot,:),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc-BLA coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(SALCohNormAvg(foi2plot,:),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_coherenceNorm_day_' int2str(days(bb))],'-dpng');
    
    SALCohAvg(SALCohAvg<0.6) = 0;
    figure(7)
    clf
    imagesc(SALCohAvg(foi2plot,:),'YData', foi(foi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc-BLA masked coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0.4 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'highFreq' filesep 'SAL_coherenceMsk_day_' int2str(days(bb))],'-dpng');
    
    
    
    %% Plot Low Frequencies
    figure(1)
    clf
    imagesc(squeeze(VPAPowAvg(1,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep  'VPA_NAc_D_' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(VPAPowAvg(2,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_BLA_D_' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(VPAPowNormAvg(1,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(VPAPowNormAvg(2,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_BLANorm_day_' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(VPACohAvg(lowfoi2plot,:),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(VPACohNormAvg(lowfoi2plot,:),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_coherenceNorm_day_' int2str(days(bb))],'-dpng');
    
    
    VPACohAvg(VPACohAvg<0.6) = 0;
    figure(7)
    clf
    imagesc(VPACohAvg(lowfoi2plot,:),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA masked coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0.4 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'VPA_coherenceMsk_day_' int2str(days(bb))],'-dpng');
    
    figure(1)
    clf
    imagesc(squeeze(SALPowAvg(1,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_NAc_day_' int2str(days(bb))],'-dpng');
    
    figure(2)
    clf
    imagesc(squeeze(SALPowAvg(2,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL BLA Power day ' int2str(days(bb))])
    colormap jet
    colorbar
    hcol = colorbar;
    hcol.Label.String = 'dB';
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_BLA_day_' int2str(days(bb))],'-dpng');
    
    figure(3)
    clf
    imagesc(squeeze(SALPowNormAvg(1,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_NAcNorm_day_' int2str(days(bb))],'-dpng');
    
    figure(4)
    clf
    imagesc(squeeze(SALPowNormAvg(2,lowfoi2plot,:)),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    colormap jet
    colorbar
    caxis([-1 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_BLANorm_Day ' int2str(days(bb))],'-dpng');
    
    figure(5)
    clf
    imagesc(SALCohAvg(lowfoi2plot,:),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc-BLA coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(SALCohNormAvg(lowfoi2plot,:),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_coherenceNorm_day_' int2str(days(bb))],'-dpng');
    
    SALCohAvg(SALCohAvg<0.6) = 0;
    figure(7)
    clf
    imagesc(SALCohAvg(lowfoi2plot,:),'YData', foi(lowfoi2plot), 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['SAL NAc-BLA masked coherence Day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([0.4 1]);
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'lowFreq' filesep 'SAL_coherenceMsk_day_' int2str(days(bb))],'-dpng');
end

NAcBLAvg = squeeze(nanmean(NAcPowAllBL,1));
imagesc(NAcBLAvg(:,1:20))

BLABLAvg = squeeze(nanmean(BLAPowAllBL,1));
imagesc(BLABLAvg(:,1:20))

CohBLAvg = squeeze(nanmean(CohAllBL,1));
imagesc(CohBLAvg(:,1:20)')
axis xy