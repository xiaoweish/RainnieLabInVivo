function do_CFC_OrigFear_TEM( r )
% DO_CFC_ORIGFEAR_TEM conducts cross-frequency analysis by 30s subtrials
%
%
%
%   Depends on global variables defined in info_origfear.
%
% written 6/9/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder ratT fsample stimuli phases 

%% create waitbar

wb = waitbar(0,['Preparing for CFC on rat #' num2str(ratT.ratnums(r))]);

%% define analysis parameters

cfc = get_cfg_TEM('CFC', 'OrigFear');
% cfc = 
%   struct with fields:
% 
%         method: 'CFC'
%         output: 'powandcsd'
%     keeptrials: 'yes'
%            pad: 32.7680
%         foilim: [0.7000 300]
%      tapsmofrq: 0.2500

%% Load inputfile

inputfile = [datafolder 'preproc' filesep num2str(ratT.ratnums(r)) filesep ...
  'AllClean_shockt_ICA_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];

data = rmvlargefields_TEM(inputfile);     % strip excess historical metadata
