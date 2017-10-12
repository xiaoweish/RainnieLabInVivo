%% Calculate baseline spectrograms and coherograms for each rat

close all; clearvars; clc;  % clean slate

set(0,'DefaultFigureWindowStyle','docked')

ft_defaults                 % set FieldTrip defaults
info_VPA_SI                 % load all background info (filenames, etc)

foi       = 2.^(0:0.2:7.2);   % freqs from 1-103 Hz progressing up by 5% each
tapsmofrq = foi/10;         % smooth each band by +/- 5%

for f = find(tapsmofrq < 0.5)  % don't care about narrower bands than this
    tapsmofrq(f) = 0.5;          % keeps time windows under 8 seconds
end

t_ftimwin = 2./tapsmofrq;   % for 3 tapers (K=3), T=2/W

% for smoothed visualization & less memory use
tshift = min(t_ftimwin)/2;
toi = 0:min(t_ftimwin)/2:910;    % time windows overlap by at least 50%

plt       = true;           % whether or not to plot spec/coherograms

%% use try-catch when running unsupervised batches
% for r = 1:size(ratT,1)
for r = 7:height(ratT)
    powSum = zeros(numel(sessions), numel(phases), 2, numel(foi), numel(toi));
    % 2 channels, 1: NAc, 2: BLA, 3: Coherence
    inputfile = [datafolder filesep 'LFPTrialData_' ...
        int2str(ratT.ratnums(r)) 'Merged.mat'];
    
    if exist(inputfile,'file')
        %% load data
        
        load(inputfile);
    end
    for s = 1:size(sessions,2)
        for p = 1:3 %numel of phases per day
            outputfile = [datafolder filesep 'wavelet_Pow_' ...
                int2str(ratT.ratnums(r)) 'D' int2str(s) '_P' int2str(p) '.mat'];
            
            %% calculate baseline spectra & coherence
            t = find(data.trialinfo(:,2) == s)';
            tp = find(data.trialinfo(:,1) == p)';
            
            try
                TrloI = ismember(t,tp);
                trials = t(TrloI);
                if isempty(trials)
                    warning(['No trials found for ' ...
                        num2str(ratT.ratnums(r)) '''s Day' int2str(s) '_P' int2str(p)]);
                else
                    disp(['Calculating spectra & coherence for Rat # ' ...
                        int2str(ratT.ratnums(r)) 'Day' int2str(s) '_P' int2str(p)]);
                    
                    channel = cell(2,1);
                    channel{1} = ratT.chNAc{r};
                    channel{2} = ratT.chBLA{r};
                    
                    cfg             = [];
                    
                    cfg.method      = 'wavelet';
                    cfg.output      = 'pow';
                    cfg.keeptrials  = 'yes';
                    cfg.trials      = trials;
                    cfg.channel     = channel;
                    cfg.foi         = foi;
                    %                     cfg.tapsmofrq   = tapsmofrq;
                    %                     cfg.t_ftimwin   = t_ftimwin;
                    cfg.toi         = toi;
                    cfg.pad = 'nextpow2'; % ??assumes longest trial is 500s??
                    cfg.outputfile  = outputfile;
                    
                    freq = ft_freqanalysis(cfg,data);
                end
            catch ME1
                
                warning(['Error while processing Rat # ' ...
                    int2str(ratT.ratnums(r)) ', ' 'Day' int2str(s) '_P' int2str(p) ...
                    '! Continuing with next in line.']);
            end
            
            %             %% calculate coherence
            %
            %                 for i = 1:size(freq.crsspctrm,1)
            %                     freq.coherence(i,:,:) = abs(freq.crsspctrm(i,1,:,:)./ ...
            %                         sqrt(freq.powspctrm(i,1,:,:).* ...
            %                         freq.powspctrm(i,2,:,:)));
            %                 end
            %
            % cfg            = [];
            % cfg.method     = 'coh';
            % cfg.channelcmb = channel;
            % fd             = ft_connectivityanalysis(cfg, freq);
            %
            %             cohTemp = squeeze(sum(freq.coherence,1,'omitnan'));
            
            %% sum power and save
            [ntrl,nch, nf, nt] = size(freq.powspctrm);
            
            powTemp = squeeze(sum(freq.powspctrm,1,'omitnan'));
            powTemp = 10.*log10(powTemp);
            
            powSum(s,p,1:2,:,:) = powTemp;
            
            %% plot, if desired
            
            if plt
                figure(1)
                imagesc(squeeze(powTemp(1,:,:)),'YData', foi, 'XData', toi)
                axis xy;
                colormap(jet); colorbar;
                xlabel('Time (seconds)');
                ylabel('Frequency (Hz)');
                caxis([20 max(max(squeeze(powTemp(1,:,:))))]);
                colormap(jet); colorbar;
                set(gca, 'FontName', 'Arial', 'FontSize', 12);

                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 16 12])
                
                title(['Rat ' int2str(ratT.ratnums(r)) 'D' int2str(s) ...
                    '_P' int2str(p) ' NAc Power']);
                
                print([figurefolder int2str(ratT.ratnums(r)) ...
                    'Spectrogram_D' int2str(s) ...
                    '_P' int2str(p) '_NAc'],'-dpng');
                
                figure(2)
                imagesc(squeeze(powTemp(2,:,:)),'YData', foi, 'XData', toi)
                axis xy;
                colormap(jet); colorbar;
                xlabel('Time (seconds)');
                ylabel('Frequency (Hz)');
                caxis([20 max(max(squeeze(powTemp(2,:,:))))]);
                colormap(jet); colorbar;
                set(gca, 'FontName', 'Arial', 'FontSize', 12);

                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 16 12])
                
                title(['Rat ' int2str(ratT.ratnums(r)) 'D' int2str(s) ...
                    '_P' int2str(p) ' BLA Power']);
                
                print([figurefolder int2str(ratT.ratnums(r)) ...
                    'Spectrogram_D' int2str(s) ...
                    '_P' int2str(p) '_BLA'],'-dpng');
                

                %                 %% put back into freq structure
                %
                %                 freq.time = toi;
                %                 freq.powspctrm = newpowspctrm;
                %
                %
                %
                %                 powPlot = sum(freqDS.powspctrm,1,'omitnan');
                %                 powPlot = squeeze(powPlot);
                %
                %                 imagesc(squeeze(powPlot(1,:,:)),'YData', foi, 'XData', toi)
                %
                %                 axis xy;
                %
                %                 print -djpeg test.jpg -r300
                %
                %                 set(gca, 'FontName', 'Arial', 'FontSize', 12);
                %                 xlabel('Phase Frequency (Hz)');
                %                 ylabel('Power (dB)');
                %                 caxis([20 80]);
                %                 colormap(jet); colorbar;
                %                 saveas(gcf,[figurefolder 'crossKL_MI2dz_'...
                %                     num2str(ratT.ratnums(r)) 'D' ...
                %                     int2str(s) 'P' char(phases(p)) '_' prlabel 'PhaseMod' ...
                %                     arlabel 'Amp' int2str(subt) '.png'])
                %                 %% display raw spectrograms & coherograms
                %
                %                 for target = 1:3
                %                     cfg                 = [];
                %
                %                     if target == 1
                %                         cfg.parameter       = 'powspctrm';
                %                         cfg.channel         = ratT.chNAc{r};
                %                     elseif target == 2
                %                         cfg.parameter       = 'powspctrm';
                %                         cfg.channel         = ratT.chBLA{r};
                %                     else
                %                         cfg.parameter       = 'coherence';
                %                         cfg.zlim            = 'zeromax';
                %                         %                             cfg.channel         = ratT.chNAc{r};
                %                         %                             cfg.refchannel      = ratT.chBLA{r};
                %                     end
                %
                %                     if ~strcmp('none',cfg.channel) && ...
                %                             (~isfield(cfg,'refchannel') || ~strcmp('none',cfg.refchannel))
                %                         figure(target);  clf;
                %                         %                             ft_singleplotTFR(cfg, freq);
                %                         ft_singleplotTFR(cfg, freqDS);
                %                         colormap(jet);
                %                         xlabel('Time (seconds)');
                %                         ylabel('Frequency (Hz)');
                %
                %                         if target < 3
                %                             set(gcf,'PaperUnits','inches','PaperPosition',[0 0 16 12])
                %
                %                             title(['Rat ' int2str(ratT.ratnums(r)) 'D' int2str(s) ...
                %                                 '_P' int2str(p) ' ' regions{target} ' Power']);
                %                             print([figurefolder int2str(ratT.ratnums(r)) ...
                %                                 'BaselineSpectrogram_D' int2str(s) ...
                %                                 '_P' int2str(p) '_' regions{target}],'-dpng');
                %                         else
                %                             set(gcf,'PaperUnits','inches','PaperPosition',[0 0 16 12])
                %
                %                             title(['Rat ' int2str(ratT.ratnums(r)) ...
                %                                 'D' int2str(s) '_P' int2str(p) ' ' ...
                %                                 ' Coherence']);
                %                             print([figurefolder int2str(ratT.ratnums(r)) ...
                %                                 'D' int2str(s) '_P' int2str(p) ...
                %                                 '_Coherogram'],'-dpng');
                %                         end
                %                     end
                %                 end
            end
            
            
            %% clear variables
            
            clearvars cfg freq;
            
            %   catch ME
            %     warning(['Error (' ME.message ') while processing Rat # ' ...
            %       int2str(ratT.ratnums(r)) ', ' phases{p} ...
            %       '! Continuing with next in line.']);
            %   end
        end
    end
    save([datafolder filesep 'wavelet_PowSum_' int2str(ratT.ratnums(r)) '.mat'], 'powSum', '-v6');
end
