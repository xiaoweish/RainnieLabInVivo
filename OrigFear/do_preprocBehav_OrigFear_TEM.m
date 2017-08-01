function do_preprocBehav_OrigFear_TEM(r)
% DO_PREPROCBEHAV_ORIGFEAR_TEM loads freezing and operant behavioral data
%
%   Loads freezing and barpressing/nosepoking data from .csv files and parses
%   them into FieldTrip structures (ft_datatype_raw and/or timelock?)
%
%   Depends on global variables defined in info_origfear.
%
% written 7/18/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder figurefolder ratT fsample stimuli phases ...
  intervals blkedges blknames mainblocks blksof7names expected regions

%% create waitbar

wb = waitbar(0,['Preparing to preprocess behavioral data for rat #' ...
  num2str(ratT.ratnums(r))]);

%% import freezing data



%% import operant behavioral data (barpressing or nosepoking)



end