%% full FT pipeline

CleanSlate  % provides a clean slate to start working with new data/scripts

starttime = tic;  % overall time
wb = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear %#ok<*SAGROW> multiple metadata variables preallocated here

steps = {'preproc','mtmconvol','mtmfft','poweranalysis','connectivityanalysis','CFC'};

% preallocate for error messages, computation time, and completion flags
% per rat (or group) and step
errlog = cell(size(ratT,1)+1, numel(steps));
comptime = NaN(size(errlog));
done = false(size(errlog));

%% loop through each step for each rat

for r = 1 %find(~ratT.excluded)'
  for s = 1:numel(steps)
    waitbar((r-1+(s-1)/numel(steps))/size(ratT,1), wb, ...
      ['Performing ' steps{s} ' for rat #' num2str(ratT.ratnums(r)) ...
      newline num2str(toc(starttime)/60) ' minutes elapsed so far'])
    
    %% check whether step was already completed
    
    if done(r,s)
      errlog{r,s} = 'already marked complete';
      continue
    end
    
    outputfolder = [datafolder steps{s} filesep num2str(ratT.ratnums(r)) filesep];
    if exist(outputfolder,'dir')
      listing = dir([outputfolder '*.mat']);
      if numel(listing) > 0
        msg = [num2str(numel(listing)) ' file(s) found in ' outputfolder];
        disp([msg  ':'])
        disp(listing.name)
        done(r,s) = strcmp('Yes',questdlg('Is this step complete?'));
        if done(r,s)
          errlog{r,s} = ['user marked complete:  ' msg];
          continue
        end
      end
    else
      mkdir(outputfolder)
    end
    
    %% perform this step for this rat
    
    try
      tic
      eval(['do_' steps{s} '_OrigFear_TEM(r);'])
      comptime(r,s) = toc;
      done(r,s) = true;   % mark complete if no errors
    catch ME
      warning(['error during ' steps{s} ' for rat ' ...
        num2str(ratT.ratnums(r)) ':' newline ME.message])
      errlog{r,s} = ME;
    end
  end   % for s = 1:numel(steps)
end   % for r = find(~ratT.excluded)'


%% aggregate results across rats, run stats, & plot

for s = find(~strcmp(steps,'preproc'))  % preproc needs no stats or plots
  waitbar((s-1)/numel(steps), wb, ...
    ['Performing group analysis of ' steps{s} ...
    newline num2str(toc(starttime)/60) ' minutes elapsed so far'])
  
  %% check whether step was already completed for group or each rat
  
  if done(end,s)
    errlog{end,s} = 'already marked complete';
    continue
  end
  
  if ~all(done(find(~ratT.excluded),s)) %#ok<FNDSB> different size
    errlog{end,s} = ['not all rats marked complete for ' steps{s}];
    warning(errlog{end,s})
    continue
  end
  
  %% perform the step
  
  try
    tic
    eval(['doGrp_' steps{s} '_OrigFear_TEM;'])
    comptime(end,s) = toc;
    done(end,s) = true;   % mark complete if no errors
  catch ME
    warning(['error during group analysis of ' steps{s} ':' newline ME.message])
    errlog{end,s} = ME;
  end
end

