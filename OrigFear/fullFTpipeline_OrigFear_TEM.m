%% full FT pipeline

CleanSlate  % provides a clean slate to start working with new data/scripts

starttime = tic;  % overall time
wb = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear %#ok<*SAGROW> multiple metadata variables preallocated here

steps = {'preproc','mtmconvol','mtmfft','power','connectivity','CFC',...
  'behavior','spikes'};

% preallocate for error messages, computation time, and completion flags
% per rat (or group) and step
errlog = cell(size(ratT,1)+1, numel(steps));
comptime = NaN(size(errlog));
done = false(size(errlog));

%% loop through each step for each rat

for r = 1 %find(~ratT.excluded)'
  for s = 1:numel(steps)
    waitbar(sum(done(:))/numel(done), wb, ...
      ['Performing ' steps{s} ' analysis for rat #' num2str(ratT.ratnums(r)) ...
      newline num2str(toc(starttime)/60) ' minutes elapsed so far'])
    
    outputfolder = [datafolder steps{s} filesep num2str(ratT.ratnums(r)) filesep];
    
    %% check whether step was already completed
    
    if done(r,s)
      errlog{r,s} = 'already marked complete';
      continue  % to next step
    end
    
    if exist(outputfolder,'dir')
      listing = dir([outputfolder '*.mat']);
      if numel(listing) > 0
        msg = [num2str(numel(listing)) ' file(s) found in ' outputfolder];
        disp([msg  ':'])
        disp({listing.name}')
        done(r,s) = strcmp('Yes',questdlg('Is this step complete?'));
        if done(r,s)
          errlog{r,s} = ['user marked complete:  ' msg];
          continue  % to next step
        end
      end   % if numel(listing) > 0
    else  % i.e., if ~exist(outputfolder,'dir')
      mkdir(outputfolder)
    end
    
    %% perform this step for this rat
    
%     try
      tic
      eval(['do_' steps{s} '_OrigFear_TEM(r);'])
      comptime(r,s) = toc;
      done(r,s) = true;   % mark complete if no errors
%     catch ME
%       warning(['error during ' steps{s} ' for rat ' ...
%         num2str(ratT.ratnums(r)) ':' newline ME.message])
%       errlog{r,s} = ME;
%     end
  end   % for s = 1:numel(steps)
end   % for r = find(~ratT.excluded)'

%% aggregate results across rats, run stats, & plot

for s = find(~ismember(steps,{'preproc','mtmconvol','mtmfft'}))  % no aggregate stats or plots for these
  waitbar(sum(done(:))/numel(done), wb, ...
    ['Performing group analysis of ' steps{s} ...
    newline num2str(toc(starttime)/60) ' minutes elapsed so far'])
  
  %% check whether step was already completed for group or each rat
  
  if done(end,s)
    errlog{end,s} = 'already marked complete';
    continue  % to next step
  end
  
  if ~all(done(find(~ratT.excluded),s)) %#ok<FNDSB> different size
    errlog{end,s} = ['not all rats marked complete for ' steps{s}];
    warning(errlog{end,s})
    continue  % to next step
  end
  
  %% perform the step
  
%   try
    tic
    eval(['doGrp_' steps{s} '_OrigFear_TEM;'])
    comptime(end,s) = toc;
    done(end,s) = true;   % mark complete if no errors
%   catch ME
%     warning(['error during group analysis of ' steps{s} ':' newline ME.message])
%     errlog{end,s} = ME;
%   end
end   % for s = each step requiring aggregate stats and/or plots

%% save errlog

save([datafolder 'errlog' datestr(now,30) ...   % with time, so it should never overwrite an old one
  '_fullFTpipeline_OrigFear_TEM'], 'errlog')

waitbar(1, wb, ['Done!  Total time: ' ...
  num2str(toc(starttime)/60) ' minutes']);
