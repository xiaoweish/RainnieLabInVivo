%% import data
% Import behavioral data from ABET exported file. Data includes: Megazine
% Entry (transit on) and tone timestamps. Data includes 7 days of
% conditioning training and 2 days on extinction training.

% Rat info and preallocate space into a structure
RatID = [361, 362, 363, 364, 377, 378, 379, 380, 391, 392, 394];
Groups = {'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';...
    'VPA';'Saline';'Saline'};
Phases = {'conditioning', [7]; 'extinction', [2]};
TLT = Phases{3} + Phases{4}; %total length of training

% 7 days of conditioning and 2 days of extinction

for r = 1:numel(RatID)
    BehavRaw(r) = struct('RatID',[],'treatment',[], 'Phases', []);
    BehavRaw(r).RatID = RatID(r);
    BehavRaw(r).treatment = Groups(r);
    BehavRaw(r).Phases = struct('conditioning', [], 'extinction', []);
    BehavRaw(r).Phases.conditioning = struct('TS', [], 'MegEtry', []);
    BehavRaw(r).Phases.conditioning(Phases{3}) = struct('TS', [], 'MegEtry', []);
    BehavRaw(r).Phases.extinction= struct('TS', [], 'MegEtry', []);
    BehavRaw(r).Phases.extinction(Phases{4})= struct('TS', [], 'MegEtry', []);
end

% import megazine entries and time stamps for conditioning training days

NotExist = false(numel(RatID),numel(Phases), Phases{3}, 2);
% 3rd days
% 4th dimension: [Magazine Entry, Tone TS]
% to be continued, how to change 0 to 1 in logical array?

for r = 1:numel(RatID)
    for d = 1:Phases{3}
        
        RC = [tserver 'Behavior' filesep 'Reinforcement conditioning' filesep ...
            int2str(RatID(r)) filesep int2str(RatID(r)) '_RC_D' int2str(d) '.csv'];
        RC_tone = [tserver 'Behavior' filesep 'Reinforcement conditioning' ...
            filesep int2str(RatID(r)) filesep int2str(RatID(r)) '_RC_D' ...
            int2str(d) '_tone.csv'];
     
        if ~exist(RC,'file')
            msgbox(['Input file MegEtr' int2str(RatID(r)) '_RC_D' int2str(d) ...
                'does not exist.'])
            NotExist(r, 1, d, 1) = true;
            BehavRaw(r).Phases.conditioning(d).MegEtry = 0; % add one entry TS at 0 second
        else BehavRaw(r).Phases.conditioning(d).MegEtry = Import1stColNumCSV(RC);
        end
       
        if ~exist(RC_tone,'file')
            msgbox(['Input file MegEtr' int2str(RatID(r)) '_RC_D' int2str(d) ...
                '_tone does not exist.'])
            NotExist(r, 1, d, Phases{4}) = true;
        else BehavRaw(r).Phases.conditioning(d).TS = Import1stColNumCSV(RC_tone);
        end
    
        if numel(BehavRaw(r).Phases.conditioning(d).TS) ~= 60
            error('tone TS less or more than 60')
        end
        
    end
end


% import megazine entries and time stamps for extinction training days
for r = 1:numel(RatID)
    for d = 1:Phases{4}
        EXT = [tserver 'Behavior' filesep 'Reinforcement conditioning' filesep ...
            int2str(RatID(r)) filesep int2str(RatID(r)) '_EXT_D' int2str(d) '.csv'];
        EXT_tone = [tserver 'Behavior' filesep 'Reinforcement conditioning' ...
            filesep int2str(RatID(r)) filesep int2str(RatID(r)) '_EXT_D' ...
            int2str(d) '_tone.csv'];
            
            if ~exist(EXT,'file')
            msgbox(['Input file MegEtr' int2str(RatID(r)) '_EXT_D' int2str(d) ...
                'does not exist.'])
            NotExist(r, 2, d, 1) = true;
            BehavRaw(r).Phases.extinction(d).MegEtry = 0; % add one entry TS at 0 second
            else BehavRaw(r).Phases.extinction(d).MegEtry = Import1stColNumCSV(EXT);
            end
        
            if ~exist(EXT_tone,'file')
                msgbox(['Input file MegEtr' int2str(RatID(r)) '_EXT_D' int2str(d) ...
                    '_tone does not exist.'])
                NotExist(r, 2, d, 2) = true;
            else BehavRaw(r).Phases.extinction(d).TS = Import1stColNumCSV(EXT_tone);
            end
            
            if numel(BehavRaw(r).Phases.extinction(d).TS) ~= 60
                error('tone TS less or more than 60')
            end
    end
end

save RCBehavRaw.mat BehavRaw

%% Reorganize data by magazine entry and timestamp
% Merge two phases, conditioning and extinction, and assign Magazine entry 
% and TS data to new structure. 
% Conditioning : day 1-7. Extinction: day 8-9

% Preallocation
MegEtyRaw(numel(RatID)) = struct('RatID',[],'treatment',[], 'day', []);
for r = 1:numel(RatID)
MegEtyRaw(r).day(TLT) = NaN;
end

TSRaw(numel(RatID)) = struct('RatID',[],'treatment',[], 'day', []);
for r = 1:numel(RatID)
TSRaw(r).day(TLT) = NaN;
end

% Assign value
for r = 1:numel(RatID)
    MegEtyRaw(r).RatID = RatID(r);
    MegEtyRaw(r).treatment = Groups(r);
    for d = 1:Phases{3}
        MegEtyRaw(r).day(d) = BehavRaw(r).Phases.conditioning(d).MegEtry;
    end
    for d = 1:Phases{4}
        MegEtyRaw(r).day(d+Phases{3}) = ...
            BehavRaw(r).Phases.extinction(d).MegEtry;
    end
end

for r = 1:numel(RatID)
    TSRaw(r).RatID = RatID(r);
    TSRaw(r).treatment = Groups(r);
    for d = 1:Phases{3}
        TSRaw(r).day(d) = BehavRaw(r).Phases.conditioning(d).TS;
    end
    for d = 1:Phases{4}
        TSRaw(r).day(d+Phases{3}) = ...
            BehavRaw(r).Phases.extinction(d).TS;
    end 
end

%%
% assign Magazine entry and TS data to new structure. 
% Conditioning : day 1-7. Extinction: day 8-9

% Conditioning 
for r = 1:numel(RatID)
    for d = 1:Phases{3}
        MegEtyRaw(r).day(d) = BehavRaw(r).Phases.conditioning(d).MegEtry;
    end
end

for r = 1:numel(RatID)
    for d = 1:Phases{4}
        MegEtyRaw(r).day(d+Phases{3}) = BehavRaw(r).Phases.extinction(d).MegEtry;
    end
end

% Extinction 
for r = 1:numel(RatID)
    for d = 1:Phases{3}
        TSRaw(r).day(d) = BehavRaw(r).Phases.conditioning(d).TS;
    end
end

for r = 1:numel(RatID)
    for d = 1:Phases{4}
        TSRaw(r).day(d+Phases{3}) = BehavRaw(r).Phases.extinction(d).TS;
    end
end

%% filter too short ITIs
% filter too short ITIs. Set Min ITI at 200ms or 500ms.
% preallocation 

MegEtyRaw200ms(9) = struct('RatID',[],'treatment',[], 'day', []);
for r = 1:numel(RatID)
    for d = 1:numel(MegEtyRaw.day)
        MegEtyRaw200ms(r).RatID = RatID(r);
        MegEtyRaw200ms(r).treatment = Groups(r);
        MegEtyRaw200ms(r).day = [];
        MegEtyRaw200ms(r).day(9) = NaN;
end

for r = 1:numel(RatID)
        MegEtyRaw500ms(r) = struct('RatID',[],'treatment',[], 'day', []);
        MegEtyRaw500ms(r).RatID = RatID(r);
        MegEtyRaw500ms(r).treatment = Groups(r);
        MegEtyRaw500ms(r).day = [];
        MegEtyRaw500ms(r).day(9) = NaN;
end



%% Calculate magazine entries during tone 

    

for r = 1:numel(RatID)
    MegEtyCT(r) = struct('RatID',[],'treatment',[], 'day', []);
    MegEtyCT(r).RatID = RatID(r);
    MegEtyCT(r).treatment = Groups(r);
    MegEtyCT(r).day = struct('Bef', [], 'Dur', [], 'Aft', []);
    MegEtyCT(r).day(9) = struct('Bef', [], 'Dur', [], 'Aft', []);
end

for r = 1:numel(RatID)
    MegEtyRaw200ms(r) = struct('RatID',[],'treatment',[], 'day', []);
    MegEtyRaw200ms(r).RatID = RatID(r);
    MegEtyRaw200ms(r).treatment = Groups(r);
    MegEtyRaw200ms(r).day = struct('Bef', [], 'Dur', [], 'Aft', []);
    MegEtyRaw200ms(r).day(9) = struct('Bef', [], 'Dur', [], 'Aft', []);
end

for r = 1:numel(RatID)
    MegEtyRaw500ms(r) = struct('RatID',[],'treatment',[], 'day', []);
    MegEtyRaw500ms(r).RatID = RatID(r);
    MegEtyRaw500ms(r).treatment = Groups(r);
    MegEtyRaw500ms(r).day = struct('Bef', [], 'Dur', [], 'Aft', []);
    MegEtyRaw500ms(r).day(9) = struct('Bef', [], 'Dur', [], 'Aft', []);
end

% Assign magazine entry data from BehavRaw to corresponding cells in
% MegEtyRaw

for r = 1:numel(RatID)
    for d = 1:Phases{3}
        RC = BehavRaw(r).Phases.extinction(d).MegEtry;
        
        MegEtyRaw(r).day(d).Dur = BehavRaw(r).Phases.conditioning(d).MegEtry
        end
       
        if ~exist(RC_tone,'file')
            msgbox(['Input file MegEtr' int2str(RatID(r)) '_RC_D' int2str(d) ...
                '_tone does not exist.'])
            NotExist(r, 1, d, 2) = true;
        else BehavRaw(r).Phases.conditioning(d).TS = Import1stColNumCSV(RC_tone);
        end
    
        if numel(BehavRaw(r).Phases.conditioning(d).TS) ~= 60
            error('tone TS less or more than 60')
        end
        
    end
end

% Import data into a cell structure of Rat#/Phase(Conditioning/Extinction)
% /Session/Data(Latency,Latency 6sec Max, MeanMegazineEntryBefore,
% MeanMegazineEnrty During)
% import raw entry counting data? can later be devided into block of 20/30
% instead of treating the whole session as one (especially for extinction
% session)




%% Calculate BER (Behavioral Enhancing Ratio)
% Megazine Enrty= ME
% BER difined as (MEdur-MRbef)/(MEdur+MEbef). If BER is NANm, BER= 0. If
% BER < 0, BER =0

%% Reorganize data and plot
% Reorganize data by data type
% rm = fitrm(t,'t0-t8 ~ Gender','WithinDesign',Time,'WithinModel','orthogonalcontrasts')
%% Statistic tests