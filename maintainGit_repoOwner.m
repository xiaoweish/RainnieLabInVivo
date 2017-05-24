%% maintain private git repo - only for the repo owner to run!
% will merge main development branch into master and merge master into all other
% branches

%% update private repo
% On a Windows machine, "error: cannot stat 'filename': Permission denied"
% may indicate that you have made local changes to the folder structure
% that can't be updated because the folder is open in Windows Explorer or
% Matlab.  Try closing both, then run the needed commands (push/pull, etc.)
% in Git Bash before reopening Matlab and rerunning this script.

% change directory to general code folder
fprintf('\n          UPDATING RAINNIELABINVIVO\n')
cd([fileparts(userpath) filesep 'GitHub' filesep 'RainnieLabInVivo'])

% fetch all remote changes
disp('     running "git fetch --all -v"')
git fetch --all -v

% list all local & remote branches
disp('     running "git branch -a -v"')
[cmdout, statout] = git('branch -a -v');

% parse cmdout into table of branches (local & remote names), marked with
% current (*), needs pull (behind), needs push (ahead)
cmdoutchar = char(splitlines(cmdout));
colI = [0 find(all(isspace(cmdoutchar),1),3,'first') size(cmdoutchar,2)];
cmdoutstr = strip(string(mat2cell(cmdoutchar, ...   % splits character matrix into cells
  ones(1,size(cmdoutchar,1)), diff(colI))));  % then converts to string array, removing leading & trailing spaces
current = startsWith(cmdoutstr(:,1),'*');
branchname = cmdoutstr(:,2);
%%% need to parse out remotes & whether they match the local branches,
%%% identify "ahead" & "behind", etc.

branchT = table(branchname,remotename,current,needspull,needspush);

% update local master branch with changes made on another computer
disp('     running "git pull origin master:master -v"')
git pull origin master:master -v

% update current WIP branch with any changes made to the master branch
disp('     running "git merge master -v"')
git merge master -v

% send changes on all branches to GitLab
disp('     running "git push origin --all -v"')
git push origin --all -v

% check status of current branch
disp('     running "git status"')
git status

%% if the GitLab repo ever starts giving 403 "Forbidden" errors...
% % like this -
% %             remote: Forbidden
% %             fatal: unable to access
% %               'https://gitlab.com/TEMadsen/RainnieLabInVivo.git/':
% %               The requested URL returned error: 403"
% % - it means GitLab has banned your IP address temporarily.  It is
% % triggered by something trying to contact the server without a proper
% % password or with some other bad configuration.  This time I made the
% % mistake of using the Matlab source control menu to push, so let's just
% % not do that anymore!  Use Matlab's git interface only for local
% % operations like commit, revert, manage branches, compare versions...
% % basically anything but push & fetch.
% %
% % To fix this error, wait an hour or so and make sure you can reach
% % gitlab.com in a web browser before trying something innocuous like:
% git remote show origin
% % If it locks you out again, you may have to take one or more of the
% % troubleshooting steps I tried yesterday:
% git remote rm origin
% git remote add origin https://gitlab.com/TEMadsen/RainnieLabInVivo.git
% % and/or delete all gitlab-related credentials in:
% %             Control Panel\User Accounts\Credential Manager
% % Then wait another hour+ and try again.  It should prompt you for your
% % password once and then remember it.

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

%% Make sure latest versions of maintainGit & setupGit are on the server

serverdir = [tserver 'Software' filesep 'Git' filesep 'userdir' filesep];

if ~isdir(serverdir)
  warning('You may not be connected to the S drive.  Skipping file upload.')
else
  [status,message] = copyfile('setupGit.m', serverdir(1:end-8));
  if status
    disp(['Successfully copied ''setupGit.m'' to ' serverdir(1:end-8)])
  else
    error(message)
  end
  
  [status,message] = copyfile('maintainGit.m', serverdir(1:end-8));
  if status
    disp(['Successfully copied ''maintainGit.m'' to ' serverdir(1:end-8)])
  else
    error(message)
  end
end