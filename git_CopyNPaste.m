%% git commands to run in Matlab!  for more info, read:  
% http://www.fieldtriptoolbox.org/development/git

%% daily startup:  run this section before starting analysis

% change directory to local copy of FieldTrip (repeat before running git
% commands from any other sections except initial set-up)
cd 'C:\Users\tmadsen\Documents\GitHub\fieldtrip'

% Switch to master branch and update the working directory
!git checkout master

% update local master branch to the latest official version of FieldTrip
!git pull upstream master  

% update personal forked copy on GitHub (aka remote repository)
!git push origin master  

% remind yourself if you had any works in progress
!git branch

% change directory back to general code folder
cd 'C:\Users\tmadsen\Documents\GitHub\RainnieLabInVivo'

%% create new branch before making changes to the code
% don't forget to report bugs here:  http://bugzilla.fieldtriptoolbox.org/
% and follow: http://www.fieldtriptoolbox.org/development/guidelines/code

% create & switch into specified branch:
!git checkout -b [branch-name]   
% replace [branch-name] with bug#### if working on a bugfix, or for an
% enhancement, use a short description of the proposed feature

%% or if continuing with a work-in-progress, switch to it & merge latest 
% changes that have been made to official FieldTrip

% Switches to the specified branch and updates the working directory
!git checkout [branch-name]  

% Combines the master branch’s history into the current branch
!git merge master  

%% at the end of every day that you've made changes to FieldTrip code, 
% commit changes (records file snapshots permanently in version history)
% and push to remote repository (changes made to local copy of FieldTrip
% are synced with personal fork of FieldTrip on GitHub)

!git add [file]  % Snapshots the file in preparation for versioning

% Record file snapshots permanently in version history with log entry - see 
% http://www.fieldtriptoolbox.org/development/guidelines/code#svn_log_messages
!git commit -m "[descriptive message]"   

% Upload all local branch commits to GitHub
!git push origin [branch-name]  

%% when ready to share with FieldTrip developers, submit a pull request at 
% https://github.com/fieldtrip/fieldtrip and note that any further commits
% pushed to this branch will also be included in the pull request, so don't
% forget to make a new branch if you want to edit something without sharing
% with the FieldTrip developers yet

%% after changes have been incorporated in the official version of 
% FieldTrip, delete the branch

% delete bugfix/enhancement branch
!git branch -D [branch-name]  

% save deletion to remote repository
!git push origin :[branch-name]   

%% review changes

% Lists all new or modified files to be committed
!git status  

% Shows file differences not yet staged
!git diff    

%% undo stuff

% Unstages the file, but preserve its contents
!git reset [file]  

% Undoes all commits after [commit], preserving changes locally
!git reset [commit]  

% Discards all history and changes back to the specified commit
!git reset --hard [commit]   

% Deletes the file from the working directory and stages the deletion
!git rm [file]   

% Removes the file from version control but preserves the file locally
!git rm --cached [file]  

% Changes the file name and prepares it for commit
!git mv [file-original] [file-renamed]   

%% initial set-up
% install git according to Matlab's instructions:
% http://www.mathworks.com/help/matlab/matlab_prog/set-up-git-source-control.html

% first time set-up according to GitHub's instructions:
% https://help.github.com/articles/set-up-git/

% for example, establish your identity
!git config --global user.name "Teresa Madsen"
!git config --global user.email braingirl@gmail.com

% Fork the main FieldTrip - Go with your web browser to
% https://github.com/fieldtrip/fieldtrip and click on the right-hand side,
% towards the top, on fork. This will create a new remote repository in
% your github account at the address:
% https://github.com/USERNAME/fieldtrip.

% move into your gitSandbox folder:
cd 'C:\Users\tmadsen\Documents\GitHub'

% Clone your remote repository here:
!git clone https://github.com/TEMadsen/fieldtrip.git

% move into the newly created directory:
cd fieldtrip

% To synchronize with the official fieldtrip repository on github, you
% should also add it as a remote. Best practice is to call it the upstream
% repository. You add it with:
!git remote add upstream https://github.com/fieldtrip/fieldtrip.git
