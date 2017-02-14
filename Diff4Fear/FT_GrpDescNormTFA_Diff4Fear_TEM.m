%% Accumulates all rats' freq into one per block, calculates descriptive
% statistics & averages for plotting

CleanSlate  % provides a clean slate to start working with new data/scripts
% by clearing all variables, figures, and the command window

info_diff4fear            % load all background info & final parameters
errlog = cell2struct(cell(size(ratT,1),numel(allchs)),allchs,2); 	% MEs saved w/in nested structure

% rats 357 & 359 need their CS+/- reversed between input & output files
revCS = false(size(ratT,1),1);
revCS([5 7]) = true;

%% which freq files to group

normtype = 'standard';  % based on FieldTrip's cfg.baselinetype = 'dB';

%% preallocate variable to store max & min of each spectrogram for use as clims

clims = NaN(numel(phases), numel(stimuli), 3, 2);  % min & max for 3 blocks of 3 per phase & stimtype

%% loop through phases

for p = 1:numel(phases)
    %% ...and both stimulus types
    
    for s = 1:numel(stimuli)
        %% ...and 3 blocks of 3 tones each
        
        for b = 1:3
            cfggrp = [];  % clear group config before starting on individual rats
            
            %% real
            groupoutput = [ratfolder filesep 'GrpAve_' normtype ...
                'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '.mat'];
            %% fake testcase
            %       groupoutput = [datafolder 'fakeGrpAve_' normtype ...
            %         'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '.mat'];
            %% real
            outputfig = [figurefolder 'GrpAve_' normtype 'NormBlock' ...
                num2str(b) stimuli{s} 'of' phases{p} '_Spectrograms'];
            %% fake testcase
            %       outputfig = [figurefolder 'fakeGrpAve_' normtype 'NormBlock' ...
            %         num2str(b) stimuli{s} 'of' phases{p} '_Spectrograms'];
            
            %% ...and finally through rats
            
            for r = 1:size(ratT,1)
                ratfolder = [datafolder num2str(ratT.ratnums(r))];
                if revCS(r)
                    rev = 'Rev';  % to find files marked as having reversed CS+/-
                else
                    rev = '';     % to leave it off
                end
                
                %% aggregate the 4 region-representative channels
                
                cfgr = [];
                cfgr.parameter = 'powspctrm';
                cfgr.tolerance = 0.1;
                %% this is the real one to run when I have server access again
                cfgr.outputfile = [ratfolder filesep 'omitnan_' normtype ...
                    'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '_' ...
                    num2str(ratT.ratnums(r)) '_4ch.mat'];
                
                %% this is a fake one to play with for now
                %         cfgr.outputfile = [datafolder 'fake_' normtype ...
                %           'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '_' ...
                %           num2str(ratT.ratnums(r)) '_4ch.mat'];
                
                cfggrp.inputfile{r} = cfgr.outputfile;
                
                %% stop here to avoid continue
                
                if exist(cfgr.outputfile,'file')
                    warning(['outputfile already exists: ' cfgr.outputfile]);
                    cfggrp.inputfile{r} = cfgr.outputfile;
                    continue
                end
                
                %% this is the real one to run when I have server access again
                for rrc = 1:numel(regions)
                    cfgr.inputfile{rrc} = [ratfolder filesep 'omitnan_' normtype ...
                        'NormBlock' num2str(b) rev stimuli{s} 'of' phases{p} '_' ...
                        num2str(ratT.ratnums(r)) bestchs(r).(regions{rrc}) '.mat'];
                    
                end
                if ~exist(cfgr.inputfile{rrc},'file')
                    warning(['inputfile missing: ' cfgr.inputfile{rrc}]);
                    % consider changing rrc
                    continue
                end
                %% this is a fake one to play with for now
                %         next = 1;   % start with 1st cell & fill as many as possible
                %         for ch = 1:numel(allchs)
                %           cfgr.inputfile{next} = [datafolder 'omitnan_' normtype ...
                %             'NormBlock' num2str(b) rev stimuli{s} 'of' phases{p} '_' ...
                %             num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
                %           if exist(cfgr.inputfile{next},'file')
                %             disp(['Yay! I have inputfile: ' cfgr.inputfile{next}]);
                %             next = next + 1;
                %           end
                %         end
                %
                %         if next > 2
                freq = ft_appendfreq(cfgr);
                
                %% rename each channel to the region it represents
                
                for rrc = 1:numel(regions)
                    freq.label{ismember(freq.label, bestchs(r).(regions{rrc}))} = ...
                        regions{rrc};
                end
                
                %% save merged rat freq file
                
                save(cfgr.outputfile,'freq');
                cfggrp.inputfile{r} = cfgr.outputfile;
                
                %         end
            end
            %% use ft_freqgrandaverage to aggregate all rats into 1 freq file
            
            goodfiles = cellfun(@exist, cfggrp.inputfile, ...
                repelem({'file'}, size(cfggrp.inputfile,2)));
            goodfiles = logical(goodfiles);
            if ~any(goodfiles)
                warning('There are no good files for this block of tones/stimuli.')
                continue
            end
            
            cfggrp.inputfile = cfggrp.inputfile(goodfiles);
            cfggrp.outputfile   = groupoutput;
            %       cfggrp.keepindividual = 'yes';
            %       cfggrp.keepindividual = 'all'
            freq = meanfreqomitnan(cfggrp);
            
            %       %% use ft_freqdescriptives to get variance & average across all rats
            %
            %       cfggrp = [];
            %
            %       cfggrp.variance     = 'yes';
            %       cfggrp.jackknife    = 'yes';
            %       cfggrp.keeptrials   = 'no';
            
            %
            %       freq = ft_freqdescriptives(cfggrp, freq);
            
            %% save max & min for later clims
            
            clims(p,s,b,1) = min(min(freq.powspctrm(:,:),[],'omitnan'),[],'omitnan');
            clims(p,s,b,2) = min(max(freq.powspctrm(:,:),[],'omitnan'),[],'omitnan');
            
        end
    end
end

%% plot all group averaged spectrograms, looping through phases

for p = 1:numel(phases)
    %% ...and both stimulus types
    
    for s = 1:numel(stimuli)
        %% ...and 3 blocks of 3 tones each
        
        for b = 1:3
            cfggrp = [];
            %% real
            groupoutput = [ratfolder filesep 'GrpAve_' normtype ...
                'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '.mat'];
            %% fake testcase
            %       groupoutput = [datafolder 'fakeGrpAve_' normtype ...
            %         'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '.mat'];
            %% real
            
            %% fake testcase
            %       outputfig = [figurefolder 'fakeGrpAve_' normtype 'NormBlock' ...
            %         num2str(b) stimuli{s} 'of' phases{p} '_Spectrograms'];
            
            %       if exist(outputfig,'file')
            %         warning(['figure already printed: ' outputfig]);
            %         continue
            %       end
            
            if ~exist(groupoutput,'file')
                warning(['group averaged output file not found: ' groupoutput])
                continue
            end
            load(groupoutput)
            %% load & plot group average spectrograms (1 subplot per region)
            
            fig = gcf; clf; %fig.WindowStyle = 'docked';
            
            for rrc = 1:numel(regions)
                outputfig = [figurefolder 'GrpAve_' normtype 'NormBlock' ...
                    regions{rrc} num2str(b) stimuli{s} 'of' phases{p} '_Spectrograms'];
%                 subplot(2,2,rrc)
                imagesc(freq.time, 1:numel(freq.freq), squeeze(freq.(cfgr.parameter)(rrc,:,:)));
                
                axis xy; colorbar; colormap(jet);
                
                P = unique(nextpow2(freq.freq));
                fticks = (2.^P(1:end-1))';   % for labeling log scale frequency axes
                base = mean(freq.freq(2:end) ./ freq.freq(1:end-1));  % ratio between foi
                fticklocs = (log(fticks) ./ log(base)) + 1; 	% convert to freq.freq indices
                
                ax = gca;
                ax.XTick = -30:10:60;
                xt = get(gca, 'XTick');
                set(gca, 'FontSize', 18)

                ax.YTick = fticklocs;
                
                ax.YTickLabel = {num2str(fticks)};

                %         switch rrc
                %           case 1
                %              ax.CLim = [min(min(min(min(clims(:,:,:,:),[],'omitnan'),[],'omitnan'),[],'omitnan'),[],'omitnan')...
                %           max(max(max(max(clims(:,:,:,:),[],'omitnan'),[],'omitnan'),[],'omitnan'),[],'omitnan')];
                %           case 2
                %           case 3
                %           case 4
                %         end

                
                ax.CLim = [-3 3];
                xlabel('Time from Tone Onset (s)','FontSize',20)
                ylabel('Frequency (Hz)','FontSize',20)
                title(['Block #' num2str(b) ' of 3 ' stimuli{s} regions{rrc} 's during ' ...
                    phases{p}])
            
            print(fig, outputfig, '-dpng', '-r300');
            end
            
            %% save figure
            
        end
    end
end

%% save errlog

disp('Analysis complete!  Saving errlog.')
save([datafolder 'errlog' datestr(now,29) ...
    '_FT_GrpDescNormTFA_Diff4Fear_TEM'],'errlog')
