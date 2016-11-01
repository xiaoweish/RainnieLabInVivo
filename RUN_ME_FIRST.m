%% Execute this file every time Matlab starts up!
% renamed from startup.m to avoid running on parallel pool workers

dbstop if error   % preferred debugging options
warning('on') %#ok<WNON>
warning('off','verbose')
warning('on','backtrace')

%% ask to check git status

button = questdlg('Update Git repositories now?', 'Check git?', ...
  'Yes','No', 'Yes');

switch button
  case 'Yes'
    maintainGit
  case 'No'
    warning('git status unknown')
    ft_defaults   % included in maintainGit
end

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
