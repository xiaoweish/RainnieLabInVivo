%% import data
% Import behavioral data from ABET exported file. Data includes: Megazine
% Entry (transit on) and tone timestamps. Data includes 7 days of
% conditioning training and 2 days on extinction training.

% Rat info and preallocate space into a structure
RatID = [361, 362, 363, 364, 377, 378, 379, 380, 391, 392, 394];
Groups = {'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';...
          'VPA';'Saline';'Saline'};
Phases = {'conditioning'; 'extinction'};
% 7 days of conditioning and 2 days of extinction 

for r = 1:numel(RatID)
BehavRaw(r) = struct('RatID',[],'treatment',[], 'phases', []);
BehavRaw(r).RatID = RatID(r);
BehavRaw(r).treatment = Groups(r);
BehavRaw(r).phases = struct('conditioning', [], 'extinction', []);
BehavRaw(r).phases.conditioning = struct('TS', [], 'MegEtry', []);
BehavRaw(r).phases.conditioning(7) = struct('TS', [], 'MegEtry', []);
BehavRaw(r).phases.extinction= struct('TS', [], 'MegEtry', []);
BehavRaw(r).phases.extinction(2)= struct('TS', [], 'MegEtry', []);
end

clear p q % necessary?


% import megazine entries and time stamps for conditioning training days

NotExist = false(numel(RatID),2, 7, 2)
% to be continued, how to change 0 to 1 in logical array?

for p = 1:numel(RatID)
for q = 1:7

RC = [tserver 'Behavior' filesep 'Reinforcement conditioning' filesep ...
    int2str(RatID(p)) filesep int2str(RatID(p)) '_RC_D' int2str(q) '.csv'];
RC_tone = [tserver 'Behavior' filesep 'Reinforcement conditioning' ...
    filesep int2str(RatID(p)) filesep int2str(RatID(p)) '_RC_D' ...
    int2str(q) '_tone.csv'];

a = [exist(RC,'file')];
if a ~= 2 
    msgbox(['Input file MegEtr' int2str(RatID(p)) '_RC_D' int2str(q) ...
        'does not exist.'])
else BehavRaw(p).phases.conditioning(q).MegEtry = ImportABET_TS(RC);    
end
clear a

a = [exist(RC_tone,'file')];
if a ~= 2
    msgbox(['Input file MegEtr' int2str(RatID(p)) '_RC_D' int2str(q) ...
        '_tone does not exist.'])
else BehavRaw(p).phases.conditioning(q).TS = ImportABET_TS(RC_tone);
end
clear a

if numel(BehavRaw(p).phases.conditioning(q).TS) ~= 60
    error('tone TS less or more than 60')
end

end
end


% import megazine entries and time stamps for extinction training days
for r = 1:numel(RatID)
for s = 1:2
EXT = [tserver 'Behavior' filesep 'Reinforcement conditioning' filesep ...
    int2str(RatID(r)) filesep int2str(RatID(r)) '_EXT_D' int2str(s) '.csv'];
EXT_tone = [[tserver 'Behavior' filesep 'Reinforcement conditioning' ...
    filesep int2str(RatID(r)) filesep int2str(RatID(r)) '_EXT_D' ...
    int2str(s) '_tone.csv'];

    a = [exist(EXT,'file')];
    if a ~= 2
    msgbox(['Input file MegEtr' int2str(RatID(p)) '_EXT_D' int2str(q) ...
        'does not exist.']) 
    else BehavRaw(r).phases.extinction(s).MegEtry = ImportABET_TS(EXT);
    end
    clear a
    
    a = [exist(EXT_tone,'file')]
    if a ~=2
    msgbox(['Input file MegEtr' int2str(RatID(p)) '_EXT_D' int2str(q) ...
        '_tone does not exist.'])
    else BehavRaw(r).phases.extinction(s).TS = ImportABET_TS(EXT_tone);
    end
    clear a
    
if numel(BehavRaw(r).phases.extinction(s).TS) ~= 60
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
rm = fitrm(t,'t0-t8 ~ Gender','WithinDesign',Time,'WithinModel','orthogonalcontrasts')
%% Statistic tests