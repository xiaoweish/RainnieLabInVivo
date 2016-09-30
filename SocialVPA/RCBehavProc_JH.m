%% import data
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