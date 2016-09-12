%% maintain git repos

%% update FieldTrip

% change directory to local copy of FieldTrip
fprintf('\n          UPDATING FIELDTRIP\n')
cd([fileparts(userpath) filesep 'GitHub' filesep 'fieldtrip'])

% update local repo with all remote changes, pruning deleted branches
disp('     running "git fetch --all --prune -v"')
git fetch --all --prune -v

% update local master branch with changes made on another computer
disp('     running "git pull origin master:master -v"')
git pull origin master:master -v 

% update local master branch to the latest official version of FieldTrip
disp('     running "git pull upstream master:master -v"')
git pull upstream master:master -v

% update current WIP branch with any changes made to the master branch
disp('     running "git merge master -v"')
git merge master -v

% update all branches of personal forked copy on GitHub (aka remote repo)
disp('     running "git push origin --all -v"')
git push origin --all -v 

% list all local & remote branches
disp('     running "git branch -a -v"')
git branch -a -v

% check status of current branch
disp('     running "git status"')
git status

%% update private repo

% change directory back to general code folder
fprintf('\n          UPDATING RAINNIELABINVIVO\n')
cd([fileparts(userpath) filesep 'GitHub' filesep 'RainnieLabInVivo'])

% update local repo with all remote changes, pruning deleted branches
disp('     running "git fetch --all --prune -v"')
git fetch --all --prune -v

% update local master branch with changes made on another computer
disp('     running "git pull origin master:master -v"')
git pull origin master:master -v 

% update current WIP branch with any changes made to the master branch
disp('     running "git merge master -v"')
git merge master -v

% send changes on current branch to GitLab (don't push all because master
% branch is protected - repo owner should push to it manually)
disp('     running "git push origin -v"')
git push origin -v 

% list all local & remote branches
disp('     running "git branch -a -v"')
git branch -a -v

% check status of current branch
disp('     running "git status"')
git status

%% update the Matlab search path in case new subfolders have been added

restoredefaultpath

% add RainnieLabInVivo with all subfolders (including .git), others without
addpath(genpath([fileparts(userpath) filesep 'GitHub' filesep ...
  'RainnieLabInVivo']), [fileparts(userpath) filesep 'GitHub' filesep ...
  'fieldtrip'], [fileparts(userpath) filesep 'GitHub' filesep ...
  'MATLAB-git'])

% then remove .git and its subfolders
rmpath(genpath([fileparts(userpath) filesep 'GitHub' filesep ...
  'RainnieLabInVivo' filesep '.git']))

% and let FieldTrip set up its custom path
ft_defaults

savepath([fileparts(userpath) filesep 'MATLAB' filesep 'pathdef.m'])

disp('Matlab search path updated')