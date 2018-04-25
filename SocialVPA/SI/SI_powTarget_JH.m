%% Calculate baseline spectrograms and coherograms for each rat

close all; clearvars; clc;  % clean slate

set(0,'DefaultFigureWindowStyle','docked')

ft_defaults                 % set FieldTrip defaults
info_VPA_SI                 % load all background info (filenames, etc)

load([datafolder 'SItimeStamp_Neural.mat'])
load([datafolder 'TFanalysisFoIToI.mat'])

%% find indices that overlap with interaction intervals
TSRatEmptyNeural;

% for rr = 1:size(TSRatEmpty,1)
%     for ss = 1:size(TSRatEmpty,2)
%         for p = 1:size(TSRatEmpty,3)

idx = [];
for ii = 1:size(TSRatEmptyNeural{r,s,p,1},1)
    idx = [idx find(toi>= TSRatEmptyNeural{r,s,p,1}(ii,1) & toi <=TSRatEmptyNeural{r,s,p,1}(ii,2))];
end
powspctrm = squeeze(nansum(freq.powspctrm,1));
NAcRatPow = squeeze(powspctrm(1,:,idx));
NAcRatPow = 10.*log10(NAcRatPow);

NAcRatPow(NAcRatPow == -inf) = NaN;
NAcRatPowMean = nanmean(NAcRatPow,2);
plot(NAcRatPowMean,'XData',foi)
%% use try-catch when running unsupervised batches

for r = 1:size(ratT,1)
    if r == 6
    else
        SumTarget = zeros(numel(sessions), numel(phases), 3, 2,numel(foi));
        % dimord: [day, phase, brain region, interaction target, foi]
        % brain regions: 1: NAc, 2: BLA, 3: Coherence
        % interaction target: 1: Rat, 2: Empty
        outputfile = [datafolder int2str(ratT.ratnums(r)) 'NeuralPower.mat'];
        
    end
    if exist(outputfile,'file')
        disp(['Outputfile for ' int2str(ratT.ratnums(r)) 'already exists. Skip!'])
    else
        for s = 1:numel(sessions)
            if r == 20 && s == 2
            else
                for p = 1:3 %numel of phases per day
                    
                    inputfile = [datafolder 'target' filesep 'mtmconvol_powandcoh_Linspace' ...
                        int2str(ratT.ratnums(r)) 'D' int2str(s) '_P' int2str(p) '.mat'];
                    
                    if exist(inputfile,'file')
                        %% load data
                        load(inputfile);
                        
                        %% find time indicies that matched with interaction intervals
                        for tgt = 1:2 % 1: rat. 2: empty cage
                            idx = [];
                            
                            for ii = 1:size(TSRatEmptyNeural{r,s,p,tgt},1)
                                idx = [idx find(freq.time>= TSRatEmptyNeural{r,s,p,1}(ii,1) & freq.time <=TSRatEmptyNeural{r,s,p,1}(ii,2))];
                            end
                            for mea = 1:3
                                if mea < 3
                                    figure(mea)
                                    SumTarget(s,p,mea,tgt,:) = squeeze(nanmean(freq.powspctrm(mea,:,idx),3));
                                    plot(10.*log10(squeeze(SumTarget(s,p,mea,tgt,:))),'XData',foi)
                                    ylabel('dB')
                                    title(['Rat #' int2str(ratT{r,1}) ' ' regions{mea} ' power, Day ' ...
                                        int2str(s) ' Phase ' int2str(p)])
                                    set(gca, 'FontName', 'Arial', 'FontSize', 12);
                                    
                                    set(gcf,'PaperUnits','inches','PaperPosition',[0 0 16 12])
                                    
                                    
                                    print([figurefolder int2str(ratT.ratnums(r)) ...
                                        'Spectrogram_D' int2str(s) ...
                                        '_P' int2str(p) '_BLA'],'-dpng');
                                    
                                elseif mea == 3
                                    figure(mea)
                                    SumTarget(s,p,mea,tgt,:) = squeeze(nanmean(freq.cohspctrm(1,:,idx),3));
                                    plot(squeeze(SumTarget(s,p,mea,tgt,:)),'XData',foi)
                                    ylabel('Coherence')
                                    ylim([0.5 1])
                                    
                                    
                                end
                                
                                xlabel('Frequency (Hz)')
                                
                            end
                            %% plot
                            
                            %
                        end
                        for s = 1:numel(sessions)
                            for rr = 1:2 % 1: NAc. 2: BLA
                                figure(rr)
                                clf
                                hold off
                                for p = 1:3 %numel of phases per day
                                    figure(rr)
                                    hold on
                                    temp = powSum(s,p,rr,:,:);
                                    temp(temp == -inf) = NaN;
                                    plot(squeeze(nanmean(temp(1,1,1,:,:),5)),'XData',foi)
                                end
                                figure(rr)
                                legend('Phase 1', 'Phase 2', 'Phase 3')
                                title(['Rat ' int2str(ratT.ratnums(r)) 'D' int2str(s) ' ' regions{rr} ' Power']);
                                xlabel('Frequency (Hz)');
                                ylabel('dB')
                                set(gca, 'FontName', 'Arial', 'FontSize', 12);
                                set(gcf,'PaperUnits','inches','PaperPosition',[0 0 16 12])
                                print([figurefolder int2str(ratT.ratnums(r)) ...
                                    'PowerSpectra_D' int2str(s) regions{rr}],'-dpng');
                            end
                        end
                    end
                end
            end
        end
    end
end