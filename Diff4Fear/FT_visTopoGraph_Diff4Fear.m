%% Calculate raw spectrograms and coherograms for each channel & trial

info_diff4fear            % load all background info & final parameters

plot = false;

%% create electrode layout for mPFC and BLA/vHipp

%% calculate mean delta, theta and gamma power
% for each channel, each rat, and both CS+ and CS-
% using two methods: averaging raw data and transform it to decible scale
% or simply averaging the decible transfromed data.
% Delta: 1.5-4 Hz
% theta: 4-8 Hz
% Gamma: 5-55 Hz

% 0 - 30 sec : freq.time{322:641}
% Delta: 1.5-4 Hz freq.freq{6:15}
% theta: 4-8 Hz freq.freq{16:22}
% Gamma: 45-55 Hz freq.freq{41:43}

TnBlk = [1 321; 322 641; 642 961]; %[-30 - 0; 0 - 30; 30 - 60] in freq.time
FBoI = [6 15; 16 22; 41 43]; %[delta; theta; gamma] in freq.freq
TnoI = {'Hab3'; 'Acq6'; 'Ext1_1'; 'Ext2_9'};

FileNotExist = false(size(ratT,1),size(TnoI,1),size(stimuli,1),size(allchs,1));
% rat#/Tn/Stimuli/Channel

RawAvg = cell(size(ratT,1),size(TnoI,1),size(stimuli,1),size(allchs,1),numel(FBoI(:,1)));
dBAvg = cell(size(ratT,1),size(TnoI,1),size(stimuli,1),size(allchs,1),numel(FBoI(:,1)));
% 4 tones of interest
% 3 FreqBand of interest

for r = 1:size(ratT,1)
    for t = 1:4
        switch t
            case 1
                p = 1;
                tn = 3;
            case 2
                p = 1;
                tn = 9;
            case 3
                p = 3;
                tn = 1;
            case 4
                p = 4;
                tn = 9;
        end
        for s = 1:size(stimuli,1)
            for ch = 1:size(allchs,1)
                inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
                    stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
                    allchs{ch} 'Spectrogram.mat'];
                if exist (inputfile,'file')
                    load(inputfile,'freq')
                    if  size(freq.freq,2) ~= 50 || size(freq.time,2) ~= 961
                        FileNotExist(r,t,s,ch) = 2;
                        disp([inputfile ' has not enough entries in freq.freq or freq.time'])
                    else
                        % Decibel transformation
                        newpowspctrm = nan(1, numel(freq.freq), numel(freq.time));
                        
                        for f = 1:numel(freq.freq)
                            for toi = 1:numel(freq.time)
                                newpowspctrm(1, f, toi) = 10*log10(freq.powspctrm(1, f, ...
                                    toi));
                            end
                        end
                        % calculate mean power in each FBoI and using RawAvg or
                        % dbAvg
                        for fb = 1:numel(FBoI(:,1))
                            RawAvg{r,t,s,ch,fb} = ...
                                10*log10(mean(mean(freq.powspctrm ...
                                (1,FBoI(fb,1):FBoI(fb,2),TnBlk(2,1):TnBlk(2,2)),'omitnan'),'omitnan'));
                            
                            dBAvg{r,t,s,ch,fb} = ...
                                mean(mean(newpowspctrm ...
                                (1,FBoI(fb,1):FBoI(fb,2):TnBlk(2,2)),'omitnan'),'omitnan');
                        end
                    end
                    clear freq newpowspctrm
                else
                    FileNotExist(r,t,s,ch) = true;
                    disp([inputfile 'does not exist'])
                end
            end
        end
    end
end

%% plot
% using imagesc or sfit
% RawAvg and dBAvg could contain NaN or []

if plot
end

