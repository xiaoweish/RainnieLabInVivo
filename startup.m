%% This file will be executed every time Matlab starts up

dbstop if error   % preferred debugging option

%% ask to check git status

button = questdlg('Update Git repositories now?', 'Check git?', ...
  'Yes','No', 'Yes');

switch button
  case 'Yes'
    maintainGit
  case 'No'
    warning('git status unknown')
end

%% prepare for FieldTrip analyses

ft_defaults   % puts the right folders in the path, etc.

%% ask to load workspace variables

button = questdlg('Load workspace variables from previous session?', ...
  'Load workspace?', 'Yes','No', 'Yes');

switch button
  case 'Yes'
    wkspcfile = [fileparts(userpath) filesep 'MATLAB' filesep ...
      'LastWorkspace.mat'];
    if exist(wkspcfile,'file')
      disp(['Loading all workspace variables from ' wkspcfile])
      load(wkspcfile)
    else
      uiimport
    end
  case 'No'
    clearvars   % gets rid of any leftover variables from this script
end

