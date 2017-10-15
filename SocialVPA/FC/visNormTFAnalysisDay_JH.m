%% Visualize normalized time-frequency analysis results

close all; clearvars; clc;    % clean slate
set(0,'DefaultFigureWindowStyle','docked') % dock figures

info_VPA_RC                    % load all background info (filenames, etc)

foi = 1.3.^(2:0.2:19);   % freqs from 0.75-150 Hz progressing up by 20% each
tapsmofrq = foi/5;             % smooth each band by +/- 20%
for f = find(tapsmofrq < 0.5)   % don't care about narrower bands than this
    tapsmofrq(f) = 0.5;           % keeps time windows under 4 seconds
end
t_ftimwin = 2./tapsmofrq;         % for 3 tapers (K=3), T=2/W
toi = -4:min(t_ftimwin)/2:12;    % time windows overlap by at least 50%

plt = true;                  % if plots are desired for each tone and rat
errcnt = 0;                   % error count
errloc = [];                  % error location (r,p,t)

days = 1:9;
toiBaseline = find(toi < -0.5 & toi > -1);
% beta =
% bk2cal = 1:27;
% bk2calD = [1,1,1,2,2,2,3,3,3,4,4,4,5,5,5,6,6,6,7,7,7,8,8,8,9,9,9];
%
SALsize = sum(strcmp(ratT{:,7},'Saline'));
VPAsize = sum(strcmp(ratT{:,7},'VPA'));
%
% VPAPowNormBeta = NaN(VPAsize,2,numel(bk2cal));
% VPAPowNormLGamma = NaN(VPAsize,2,numel(bk2cal));
% VPAPowNormHGamma = NaN(VPAsize,2,numel(bk2cal));
% SALPowNormBeta =NaN(VPAsize,2,numel(bk2cal));
% SALPowNormLGamma = NaN(VPAsize,2,numel(bk2cal));
% SALPowNormHGamma = NaN(VPAsize,2,numel(bk2cal));
% SALCohBeta = NaN(SALsize,2,numel(bk2cal));
% SALCohLGamma = NaN(SALsize,2,numel(bk2cal));
% SALCohHGamma = NaN(SALsize,2,numel(bk2cal));
% VPACohBeta = NaN(SALsize,numel(bk2cal));
% VPACohLGamma = NaN(SALsize,2,numel(bk2cal));
% VPACohHGamma = NaN(SALsize,2,numel(bk2cal));

%10-30
%30-55
%55-80
%80-110


%% use try-catch when running unsupervised batches
for bb = 1:numel(days)
    VPACohbaseline =  NaN(VPAsize,numel(foi));
    VPAPowbaseline = NaN(VPAsize,2,numel(foi));
    VPAPow = NaN(VPAsize,2,numel(foi),numel(toi));
    VPACoh = NaN(VPAsize, numel(foi),numel(toi));
    
    SALCohbaseline =  NaN(SALsize,numel(foi));
    SALPowbaseline =  NaN(SALsize,2,numel(foi));
    SALPow = NaN(SALsize,2,numel(foi),numel(toi));
    SALCoh = NaN(SALsize, numel(foi),numel(toi));
    
    for rr = 1:size(ratT,1)
        gr = ratT{rr,7};
        
        inputfile = [datafolder 'FC' filesep 'SpecCoherograms_' ...
            int2str(ratT.ratnums(rr)) '-4to12_D' int2str(day(bb)) '.mat'];
        load(inputfile)
        
        % calculate coherence
        freq.coherence      = NaN(size(freq.crsspctrm));
        freq.coherence(1,:,:) = abs(freq.crsspctrm(1,:,:)./ ...
            sqrt(freq.powspctrm(1,:,:).* ...
            freq.powspctrm(2,:,:)));
        
        
        % reorganize data to new structure
        if strcmp(gr, 'VPA') ==1
            grID = sum(VPAInd(1:rr));
            outputfileVPA = [datafolder 'FC' filesep 'SpecCoherograms_' ...
                'VPA_D' int2str(days(bb)) '.mat'];
            VPAPow(grID,:,:,:) = freq.powspctrm;
            VPAPowbaseline(grID,:,:) = nanmean(freq.powspctrm(:,:,toiBaseline),3);
            VPACoh(grID,:,:) = squeeze(freq.coherence);
            VPACohbaseline(grID,:) = nanmean(squeeze(freq.coherence(:,:,toiBaseline)),2);
            
        elseif strcmp(gr, 'Saline') ==1
            grID = sum(SALInd(1:rr));
            outputfileSAL = [datafolder 'FC' filesep 'SpecCoherograms_' ...
                'SAL_D' int2str(days(bb)) '.mat'];
            SALPow(grID,:,:,:) = freq.powspctrm;
            SALPowbaseline(grID,:,:) = nanmean(freq.powspctrm(:,:,toiBaseline),3);
            SALCoh(grID,:,:) = squeeze(freq.coherence);
            SALCohbaseline(grID,:) = nanmean(squeeze(freq.coherence(:,:,toiBaseline)),2);
            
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
                VPAPowNorm(rr,rgn,ff,:) = VPAPow(rr,rgn,ff,:)./VPAPowbaseline(rr,rgn,ff);
                SALPowNorm(rr,rgn,ff,:) = SALPow(rr,rgn,ff,:)./SALPowbaseline(rr,rgn,ff);
            end
            VPACohNorm(rr,ff,:) = VPACoh(rr,ff,:) - VPACohbaseline(rr,ff);
            SALCohNorm(rr,ff,:) = SALCoh(rr,ff,:) - SALCohbaseline(rr,ff);
        end
    end
    % converting power to dB
    VPAPowNorm = 10.*log10(VPAPowNorm);
    VPAPow = 10.*log10(VPAPow);
    SALPowNorm = 10.*log10(SALPowNorm);
    SALPow = 10.*log10(SALPow);
    %
    %     VPAPowNormBeta(:,:,bb) = nanmean(nanmean(VPAPowNorm(:,:,23:27,234:458),4),3);
    %     VPAPowNormLGamma(:,:,bb) = nanmean(nanmean(VPAPowNorm(:,:,26:29,234:458),4),3);
    %     VPAPowNormHGamma(:,:,bb) = nanmean(nanmean(VPAPowNorm(:,:,30:33,234:458),4),3);
    %     SALPowNormBeta(:,:,bb) = nanmean(nanmean(SALPowNorm(:,:,23:27,234:458),4),3);
    %     SALPowNormLGamma(:,:,bb) = nanmean(nanmean(SALPowNorm(:,:,26:29,234:458),4),3);
    %     SALPowNormHGamma(:,:,bb) = nanmean(nanmean(SALPowNorm(:,:,30:33,234:458),4),3);
    %     SALCohBeta(:,bb) = nanmean(nanmean(SALCoh(:,23:27,234:458),3),2);
    %     SALCohLGamma(:,bb) = nanmean(nanmean(SALCoh(:,26:29,234:458),3),2);
    %     SALCohHGamma(:,bb) = nanmean(nanmean(SALCoh(:,30:33,234:458),3),2);
    %     VPACohBeta(:,bb) = nanmean(nanmean(VPACoh(:,23:27,234:458),3),2);
    %     VPACohLGamma(:,bb) = nanmean(nanmean(VPACoh(:,26:29,234:458),3),2);
    %     VPACohHGamma(:,bb) = nanmean(nanmean(VPACoh(:,30:33,234:458),3),2);
    
    VPAPowAvg = squeeze(nanmean(VPAPow,1));
    VPAPowNormAvg = squeeze(nanmean(VPAPowNorm,1));
    VPACohAvg = squeeze(nanmean(VPACoh,1));
    VPACohNormAvg = squeeze(nanmean(VPACohNorm,1));
    
    SALPowAvg = squeeze(nanmean(SALPow,1));
    SALPowNormAvg = squeeze(nanmean(SALPowNorm,1));
    SALCohAvg = squeeze(nanmean(SALCoh,1));
    SALCohNormAvg = squeeze(nanmean(SALCohNorm,1));
    
    %         figure(1)
    %         clf
    %         imagesc(squeeze(VPAPowAvg(1,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['VPA NAc Power day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         hcol = colorbar;
    %         hcol.Label.String = 'dB';
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep  'VPA_NAc_D_' int2str(days(bb))],'-dpng');
    %
    %         figure(2)
    %         clf
    %         imagesc(squeeze(VPAPowAvg(2,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['VPA BLA Power day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         hcol = colorbar;
    %         hcol.Label.String = 'dB';
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'VPA_BLA_D_' int2str(days(bb))],'-dpng');
    %
    %         figure(3)
    %         clf
    %         imagesc(squeeze(VPAPowNormAvg(1,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['VPA NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    %         colormap jet
    %         colorbar
    %         caxis([-2 2]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'VPA_NAcNorm_day_' int2str(days(bb))],'-dpng');
    %
    %         figure(4)
    %         clf
    %         imagesc(squeeze(VPAPowNormAvg(2,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['VPA BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    %         colormap jet
    %         colorbar
    %         caxis([-2 2]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'VPA_BLANorm_day_' int2str(days(bb))],'-dpng');
    %
    %
    %
    %         figure(5)
    %         clf
    %         imagesc(VPACohAvg,'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['VPA NAc-BLA coherence day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         caxis([0 1]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'VPA_coherence_day_' int2str(days(bb))],'-dpng');
    
    figure(6)
    clf
    imagesc(VPACohNormAvg,'YData', foi, 'XData', toi)
    axis xy
    ylabel('Frequency (Hz)')
    xlabel('seconds')
    title(['VPA NAc-BLA normalized coherence day ' int2str(days(bb))])
    colormap jet
    colorbar
    caxis([-0.2 0.2]);
    
    %% choose ticks for freqency axis
%     cfg.fticks = [9 15];
    cfg.fticks = 2.^unique(nextpow2(foi));
    nticks = cfg.fticks;
    linspc = diff(foi);
    logspc = foi(2:end)./foi(1:end-1);
    tol = 0.01;
    faxis = 1:numel(foi);
    
    if ~any(abs(logspc-mean(logspc)) > tol) % log spacing
        P = unique(nextpow2(foi));
        while numel(P) < nticks(1)
            P = unique([P-diff(P(1:2))/2; P]);
        end
        while numel(P) > nticks(2)
            P = P(1:2:end);
        end
        cfg.fticks = unique(round(2.^P,3,'significant'));
    else  % linearly space nticks indices throughout freq.freq
        ftickI = round(linspace(nearest(foi,1),numel(foi), ...
            round(mean(nticks))));
        cfg.fticks = unique(round(foi(ftickI),3,'significant'));
    end
    
    ftickI = zeros(size(cfg.fticks));
    for f = 1:numel(cfg.fticks)
        [~,ftickI(f)] = min(abs(foi - cfg.fticks(f)));
%         ftickI(f) = nearest(foi,cfg.fticks(f));
    end
    cfg.fticks = unique(round(foi(ftickI),3,'significant'));
    ftickI = unique(ftickI);
    
    
    linY = linspace(86/round(1.3^19-1.3^2));
    fTickI = downsample(1:numel(linY),18,1);
    fTicks = downsample(foi,18,1);

    yticks(fTickI)
    yticklabels(cellstr(num2str(fTicks')));
    
    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    print([figurefolder 'toi16' filesep 'VPA_coherenceNorm_day_' int2str(days(bb))],'-dpng');
    
    
    %         VPACohAvg(VPACohAvg<0.6) = 0;
    %         figure(7)
    %         clf
    %         imagesc(VPACohAvg,'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['VPA NAc-BLA masked coherence day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         caxis([0.4 1]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'VPA_coherenceMsk_day_' int2str(days(bb))],'-dpng');
    %
    %         figure(1)
    %         clf
    %         imagesc(squeeze(SALPowAvg(1,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL NAc Power day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         hcol = colorbar;
    %         hcol.Label.String = 'dB';
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_NAc_day_' int2str(days(bb))],'-dpng');
    %
    %         figure(2)
    %         clf
    %         imagesc(squeeze(SALPowAvg(2,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL BLA Power day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         hcol = colorbar;
    %         hcol.Label.String = 'dB';
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_BLA_day_' int2str(days(bb))],'-dpng');
    %
    %         figure(3)
    %         clf
    %         imagesc(squeeze(SALPowNormAvg(1,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL NAc Power day ' int2str(days(bb)) ', pre-tone normalized'])
    %         colormap jet
    %         colorbar
    %         caxis([-2 2]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_NAcNorm_day_' int2str(days(bb))],'-dpng');
    %
    %         figure(4)
    %         clf
    %         imagesc(squeeze(SALPowNormAvg(2,:,:)),'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL BLA Power day ' int2str(days(bb)) ', pre-tone normalized'])
    %         colormap jet
    %         colorbar
    %         caxis([-2 2]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_BLANorm_Day ' int2str(days(bb))],'-dpng');
    %
    %         figure(5)
    %         clf
    %         imagesc(SALCohAvg,'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL NAc-BLA coherence Day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         caxis([0 1]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_coherence_day_' int2str(days(bb))],'-dpng');
    %
    %         figure(6)
    %         clf
    %         imagesc(SALCohNormAvg,'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL NAc-BLA normalized coherence day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         caxis([-0.2 0.2]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_coherenceNorm_day_' int2str(days(bb))],'-dpng');
    %
    %         SALCohAvg(SALCohAvg<0.6) = 0;
    %         figure(7)
    %         clf
    %         imagesc(SALCohAvg,'YData', foi, 'XData', toi)
    %         axis xy
    %         ylabel('Frequency (Hz)')
    %         xlabel('seconds')
    %         title(['SAL NAc-BLA masked coherence Day ' int2str(days(bb))])
    %         colormap jet
    %         colorbar
    %         caxis([0.4 1]);
    %         set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
    %         print([figurefolder 'toi16' filesep 'SAL_coherenceMsk_day_' int2str(days(bb))],'-dpng');
    
end

%
% VPAPowNormBetaNAc = squeeze(VPAPowNormBeta(:,1,:,:));
% VPAPowNormLGammaNAc = squeeze(VPAPowNormLGamma(:,1,:,:));
% VPAPowNormHGammaNAc = squeeze(VPAPowNormHGamma(:,1,:,:));
% SALPowNormBetaNAc = squeeze(SALPowNormBeta(:,1,:,:));
% SALPowNormLGammaNAc = squeeze(SALPowNormLGamma(:,1,:,:));
% SALPowNormHGammaNAc = squeeze(SALPowNormHGamma(:,1,:,:));
% VPAPowNormBetaBLA = squeeze(VPAPowNormBeta(:,2,:,:));
% VPAPowNormLGammaBLA = squeeze(VPAPowNormLGamma(:,2,:,:));
% VPAPowNormHGammaBLA = squeeze(VPAPowNormHGamma(:,2,:,:));
% SALPowNormBetaBLA = squeeze(SALPowNormBeta(:,2,:,:));
% SALPowNormLGammaBLA = squeeze(SALPowNormLGamma(:,2,:,:));
% SALPowNormHGammaBLA = squeeze(SALPowNormHGamma(:,2,:,:));
%
%
% VPAPowNormBetaNAcD = NaN(VPAsize,7);
% VPAPowNormLGammaNAcD = NaN(VPAsize,7);
% VPAPowNormHGammaNAcD = NaN(VPAsize,7);
% SALPowNormBetaNAcD = NaN(SALsize,7);
% SALPowNormLGammaNAcD = NaN(SALsize,7);
% SALPowNormHGammaNAcD = NaN(SALsize,7);
% VPAPowNormBetaBLAD = NaN(VPAsize,7);
% VPAPowNormLGammaBLAD = NaN(VPAsize,7);
% VPAPowNormHGammaBLAD = NaN(VPAsize,7);
% SALPowNormBetaBLAD = NaN(SALsize,7);
% SALPowNormLGammaBLAD = NaN(SALsize,7);
% SALPowNormHGammaBLAD = NaN(SALsize,7);
%
% for dd = 1:7
%     kk = 3*(dd-1)+1:3*(dd-1)+3;
% VPAPowNormBetaNAcD(:,dd) = squeeze(mean(VPAPowNormBeta(:,1,kk),3));
% VPAPowNormLGammaNAcD(:,dd) = squeeze(mean(VPAPowNormLGamma(:,1,kk),3));
% VPAPowNormHGammaNAcD(:,dd) = squeeze(mean(VPAPowNormHGamma(:,1,kk),3));
% SALPowNormBetaNAcD(:,dd) = squeeze(mean(SALPowNormBeta(:,1,kk),3));
% SALPowNormLGammaNAcD(:,dd) = squeeze(mean(SALPowNormLGamma(:,1,kk),3));
% SALPowNormHGammaNAcD(:,dd) = squeeze(mean(SALPowNormHGamma(:,1,kk),3));
% VPAPowNormBetaBLAD(:,dd) = squeeze(mean(VPAPowNormBeta(:,2,kk),3));
% VPAPowNormLGammaBLAD(:,dd) = squeeze(mean(VPAPowNormLGamma(:,2,kk),3));
% VPAPowNormHGammaBLAD(:,dd) = squeeze(mean(VPAPowNormHGamma(:,2,kk),3));
% SALPowNormBetaBLAD(:,dd) = squeeze(mean(SALPowNormBeta(:,2,kk),3));
% SALPowNormLGammaBLAD(:,dd) = squeeze(mean(SALPowNormLGamma(:,2,kk),3));
% SALPowNormHGammaBLAD(:,dd) = squeeze(mean(SALPowNormHGamma(:,2,kk),3));
% end
%
% SALCohBetaD = NaN(SALsize,7);
% SALCohLGammaD = NaN(SALsize,7);
% SALCohHGammaD = NaN(SALsize,7);
% VPACohBetaD = NaN(VPAsize,7);
% VPACohLGammaD = NaN(VPAsize,7);
% VPACohHGammaD = NaN(VPAsize,7);
%
% for dd = 1:7
%     kk = 3*(dd-1)+1:3*(dd-1)+3;
%     SALCohBetaD(:,dd) = mean(SALCohBeta(:,kk));
%     SALCohLGammaD(:,dd) = mean(SALCohLGamma(:,kk));
%     SALCohHGammaD(:,dd) = mean(SALCohHGamma(:,kk));
%     VPACohBetaD(:,dd) = mean(VPACohBeta(:,kk));
%     VPACohLGammaD(:,dd) = mean(VPACohLGamma(:,kk));
%     VPACohHGammaD(:,dd) = mean(VPACohHGamma(:,kk));
% end
%
