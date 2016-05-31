% maintain git repos

%% update FieldTrip

% change directory to local copy of FieldTrip
disp('          UPDATING FIELDTRIP')
cd([fileparts(userpath) filesep 'GitHub' filesep 'fieldtrip'])

% Switch to master branch and update the working directory
disp('     running "git checkout master"')
!git checkout master

% update local master branch to the latest official version of FieldTrip
disp('     running "git pull upstream master"')
!git pull upstream master  

% update personal forked copy on GitHub (aka remote repository)
disp('     running "git push origin master"')
!git push origin master  

% remind yourself if you had any works in progress
disp('     running "git branch"')
!git branch
disp('     running "git status"')
!git status

%% update private repo

% change directory back to general code folder
disp('          UPDATING RAINNIELABINVIVO')
cd([fileparts(userpath) filesep 'GitHub' filesep 'RainnieLabInVivo'])

% Switch to master branch and update the working directory
disp('     running "git checkout master"')
!git checkout master

% update local master branch to the version on GitLab
disp('     running "git pull origin master"')
!git pull origin master  

% remind yourself if you had any works in progress
disp('     running "git branch"')
!git branch
disp('     running "git status"')
!git status
