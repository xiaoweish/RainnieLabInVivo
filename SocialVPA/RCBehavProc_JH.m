%% import data
% Import behavioral data from ABET exported file. Data includes: Megazine
% Entry (transit on) and tone timestamps. Data includes 7 days of
% conditioning training and 2 days on extinction training.

% Import megazine entry data
RatID = [361, 362, 363, 364, 377, 378, 379, 380, 391, 392, 394];
groups = {'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';...
          'VPA';'Saline';'Saline'}
phases = {'conditioning'; 'extinction'}

For p = 1:numel(RatID)
m = int2str(RatID(1))
BehavRaw = struct('RatID',[],'treatment',[], 'phase', [])
BehavRaw.phase = struct('cellstr(phases(1))', [], 'cellstr(phases(2))', [])
BehavRaw(numel(RatID)) = {[], [], []}
% 7 days of conditioning and 2 days of extinction 


      
For p = 1:numel(RatID)
For q = 1:9
ImportMegEntry([tserver 'Behavior' filesep 'Reinforcement conditioning'...
               filesep int2str(RatID(1)) filesep int2str(RatID(p)) ...
               '_RC_D' int2str(q) '.csv'])

= Evnt_Time
           
end


      
      ['tserver 'Analyses' filesep 'MWAconfigs' filesep']
ImportMegEntry(
/Volumes/yerkes2/DRLab/Teresa/Behavior/Reinforcement conditioning/361/361_RC_D1.csv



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