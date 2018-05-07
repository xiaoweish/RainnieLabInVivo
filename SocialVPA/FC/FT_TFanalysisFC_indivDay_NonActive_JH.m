%% Calculate raw spectrograms and coherograms for each trial

close all; clearvars; clc;  % clean slate
set(0,'DefaultFigureWindowStyle','docked') % dock figures

info_VPA_RC               % load all background info (filenames, etc)

foi = 1.5:0.5:100;   % freqs from 0.75-150 Hz progressing up by 20% each
% foi = 2:1:30;   % freqs from 0.75-150 Hz progressing up by 20% each

tapsmofrq = 0.5;             % smooth each band by +/- 20%

t_ftimwin = 2./tapsmofrq;         % for 3 tapers (K=3), T=2/W
toi = 12:min(t_ftimwin)/2:22;    % time windows overlap by at least 50%

day = 1:9;

toiBaseline = find(toi < -0.5 & toi > -1);

highfoi2plot = find(foi <110 & foi > 30);
lowfoi2plot = find(foi <40 & foi > 1.5);

%% use try-catch when running unsupervised batches
for r = 1:size(ratT,1)
    for dd = 1:numel(phases)
        for fn = 1:size(nexfile{r,dd},1)  % file number w/in a phase
            % Tone-triggered trials with artifacts removed (except for fake
            % tone on/off artifacts).  Best for spectrograms & coherograms.
            inputfile = [datafolder filesep 'FullData' filesep 'clean' filesep 'NonActive' filesep...
                'CleanLFPTrialData_' int2str(ratT.ratnums(r)) phases{dd} num2str(fn) '_nonActive.mat'];
            
            % Each tone will have its own output file.  Checking here for one
            % of the last tones.
            if size(nexfile{r,dd},1) == 1
                outputfile = [datafolder 'FullData' filesep 'FC' filesep 'TFAnalysis' filesep 'NonActive' filesep ...
                    'RedoPowCoh_' int2str(ratT.ratnums(r)) phases{dd} 'Full.mat'];
            else
                outputfile = [datafolder 'FullData' filesep 'FC' filesep 'TFAnalysis' filesep 'NonActive' filesep ...
                    'RedoPowCoh_' int2str(ratT.ratnums(r)) phases{dd} num2str(fn) '.mat'];
            end
            if exist(outputfile,'file')
                disp([outputfile ' already exists.  Skipping rat.'])
            else
                disp(['Calculating spectra & coherence during non-active period for trials of '...
                    num2str(ratT.ratnums(r)) '''s Day ' int2str(day(dd)) ' file '  int2str(fn)]);
                load(inputfile);
                
                %% find trials that's too short
                minLen = 3;
                data.length = (data.sampleinfo(:,2)-data.sampleinfo(:,1))/1000;
                shortTrlIdx = find(data.length < minLen);
                
                cfg                                 = [];
                cfg.artfctdef.tooShort.artifact     = data.sampleinfo(shortTrlIdx,:);
                cfg.artfctdef.reject                = 'partial';
                
                data = ft_rejectartifact(cfg,data);
                
                %% calculate spectrograms & coherograms
                if mod(numel(data.trialinfo),80) ~= 0
                    SubSession = floor(numel(data.trialinfo)/80)+1;
                else
                    SubSession = floor(numel(data.trialinfo)/80);
                end
                for subs = 1:SubSession
                    channel = cell(2,1);
                    channel{1} = ratT.chNAc{r};
                    channel{2} = ratT.chBLA{r};
                    cfg                                 = [];

                    cfg             = get_cfg_TEM('mtmconvol','foodNonActive')
%                     
%                     
%                     cfg.method      = 'mtmconvol';
%                     cfg.output      = 'powandcsd';
%                     cfg.keeptrials  = 'no';
                    cfg.channel     = channel;
%                     cfg.foi         = foi;
%                     %                 cfg.trials      = 1:80;
%                     cfg.toi = toi;
%                     cfg.trial = 1;
%                     cfg.tapsmofrq   = tapsmofrq;
%                     cfg.t_ftimwin   = t_ftimwin;
%                     cfg.taper      = 'dpss';
%                     cfg.pad = 'nextpow2'; % assumes longest trial is 500s
%                     
                    %                 cfg.outputfile  = outputfile;
                    
                    freq = ft_freqanalysis(cfg,data);
                end
                max = 0;
                for trls = 1:size(data.time,1)
                temp = size(data.time{trls},2);
                if temp > max
                    max = temp;
                end
                end
                if ~any(any(any(~isnan(freq.powspctrm))))
                    error('Only NaNs output from freqanalysis');
                end
                
                freq.coherence      = NaN(size(freq.crsspctrm));
                freq.coherence(1,:) = abs(freq.crsspctrm(1,:,:)./ ...
                    sqrt(freq.powspctrm(1,:).* ...
                    freq.powspctrm(2,:)));
                
                freq.totaltrial = data.trialinfo(end,1);
                
                save(outputfile,'freq','-v7.3')
                
                %% low freq
                plot(10.*log10(squeeze(freq.powspctrm(1,lowfoi2plot))),'XData', foi(lowfoi2plot))
                xlabel('Frequency (Hz)')
                ylabel('dB')
                title(['Rat # ' int2str(ratT.ratnums(r)) ' NAc Power ' phases{dd} ', Non-Active Period'])
                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
                print([figurefolder 'Han_LF_NonActive_Rat' int2str(ratT.ratnums(r)) '_NAc_D' phases{dd} num2str(fn)],'-dpng');
                
                plot(10.*log10(squeeze(freq.powspctrm(2,lowfoi2plot))),'XData', foi(lowfoi2plot))
                xlabel('Frequency (Hz)')
                ylabel('dB')
                title(['Rat # ' int2str(ratT.ratnums(r)) ' BLA Power ' phases{dd} ', Non-Active Period'])
                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
                print([figurefolder 'Han_LF_NonActive_Rat' int2str(ratT.ratnums(r)) '_BLA_D' phases{dd} num2str(fn)],'-dpng')
                
                plot(freq.coherence(1,lowfoi2plot),'XData', foi(lowfoi2plot))
                xlabel('Frequency (Hz)')
                ylabel('coherence')
                title(['Rat # ' int2str(ratT.ratnums(r)) ' Coherence ' phases{dd} ', Non-Active Period'])
                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
                print([figurefolder 'Han_LF_NonActive_Rat' int2str(ratT.ratnums(r)) '_Coherence_D' phases{dd} num2str(fn)],'-dpng')
                
                %% high freq
                plot(10.*log10(squeeze(freq.powspctrm(1,highfoi2plot))),'XData', foi(highfoi2plot))
                xlabel('Frequency (Hz)')
                ylabel('dB')
                title(['Rat # ' int2str(ratT.ratnums(r)) ' NAc Power ' phases{dd} ', Non-Active Period'])
                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
                print([figurefolder 'Han_HF_NonActive_Rat' int2str(ratT.ratnums(r)) '_NAc_D' phases{dd} num2str(fn)],'-dpng');
                
                plot(10.*log10(squeeze(freq.powspctrm(2,highfoi2plot))),'XData', foi(highfoi2plot))
                xlabel('Frequency (Hz)')
                ylabel('dB')
                title(['Rat # ' int2str(ratT.ratnums(r)) ' BLA Power ' phases{dd} ', Non-Active Period'])
                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
                print([figurefolder 'Han_HF_NonActive_Rat' int2str(ratT.ratnums(r)) '_BLA_D' phases{dd} num2str(fn)],'-dpng')
                
                plot(freq.coherence(1,highfoi2plot),'XData', foi(highfoi2plot))
                xlabel('Frequency (Hz)')
                ylabel('coherence')
                title(['Rat # ' int2str(ratT.ratnums(r)) ' Coherence ' phases{dd} ', Non-Active Period'])
                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 8 8])
                print([figurefolder 'Han_HF_NonActive_Rat' int2str(ratT.ratnums(r)) '_Coherence_D' phases{dd} num2str(fn)],'-dpng')
                
                %% append results to freqFull if this session contains multiple recordings
                if size(nexfile{r,dd},1) > 1 && fn == 1
                    freqFull = freq;
                    freqFull.NAcPow = freq.powspctrm (1,:);
                    freqFull.BLAPow = freq.powspctrm (2,:);
                elseif size(nexfile{r,dd},1) > 1 && fn == size(nexfile{r,dd},1)
                    freqFull.NAcPow(fn,:) = freq.powspctrm (1,:);
                    freqFull.BLAPow(fn,:) = freq.powspctrm (2,:);
                    freqFull.coherence(fn,:) = freq.coherence(1,:);
                    freqFull.totaltrial(fn) = freq.totaltrial;
                    
                    % compute weighted average
                    
                    freqFull.powspctrm(1,:) = sum(freqFull.NAcPow.*freqFull.totaltrial',1)/sum(freqFull.totaltrial);
                    freqFull.powspctrm(2,:) = sum(freqFull.BLAPow.*freqFull.totaltrial',1)/sum(freqFull.totaltrial);
                    freqFull.coherence = sum(freqFull.coherence.*freqFull.totaltrial',1)/sum(freqFull.totaltrial);
                    
                    freq = freqFull;
                    
                    outputfile = [datafolder 'FullData' filesep 'FC' filesep 'TFAnalysis' filesep 'NonActive' filesep ...
                        'PowCoh_' int2str(ratT.ratnums(r)) phases{dd} 'Full.mat'];
                    save(outputfile,'freq','-v7.3')
                    
                    clearvars freqFull
                    
                elseif size(nexfile{r,dd},1) > 1 && fn > 1
                    freqFull.NAcPow(fn,:) = freq.powspctrm (1,:);
                    freqFull.BLAPow(fn,:) = freq.powspctrm (2,:);
                    freqFull.coherence(fn,:) = freq.coherence(1,:);
                    freqFull.totaltrial(fn) = freq.totaltrial;
                end
                
                clearvars data cfg freq
                
            end
        end
    end
end

% imagesc(squeeze(freq.powspctrm(1,:,:)),'YData', foi, 'XData', toi)
% axis xy
% ylabel('Frequency (Hz)')
% xlabel('seconds')
% colormap jet
% colorbar