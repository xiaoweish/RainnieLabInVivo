%% initial set-up for Git
% (1) install git according to Matlab's instructions:
% http://www.mathworks.com/help/matlab/matlab_prog/set-up-git-source-control.html

% (2) do the first time set-up according to GitHub's instructions:
% https://help.github.com/articles/set-up-git/

% for example, establish your identity
!git config --global user.name "Teresa Madsen"
!git config --global user.email braingirl@gmail.com

% (3) Fork the main FieldTrip - Go with your web browser to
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
