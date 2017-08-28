function [ output_args ] = do_RidgeVbehav_OrigFear_TEM( r )
% DO_RIDGEVBEHAV_ORIGFEAR_TEM correlates piWav & tfRidge data with behavior:
%   1) load piWav & 1.5x tfRidge data
%   2) align operant data with neural
%       a) # of responses per 30s BDA tone period w/ tfRidge frequency mean &
%           variance in same 30s period
%       b) BSR per tone 
%       c) response-triggered average +/- SEM for each tfridge metric 
%       d) peristimulus (tone-triggered) time histogram of operant responses &
%           tfridge metrics
%   3) align freezing data with neural
%       a) % freezing per 30s BDA tone period w/ tfRidge frequency mean &
%           variance in same 30s period
%       b) increase in freezing per tone
%   4) run stats correlating neural activity with current behaviors
%   5) run stats correlating neural response during/after one tone with
%       behavioral response to next tone
%
% written 8/23/17 by Teresa E. Madsen, Ph.D.

%% import global metadata structure

global exptMeta

if isempty(exptMeta);   info_origfear;   end

%% check inputs & assign defaults

if nargin == 0      % like when I just hit "Run and Time" in the Editor tab
  r       = 1;      % poster rat
end

% tfridge options
spectype  = 'piWav';
wMult     = 1.5;

%% list neural inputfiles

listing = dir([exptMeta.datafolder 'tfRidge' filesep ...
  num2str(exptMeta.ratT.ratnums(r)) filesep '*_' ...  % wildcards allow for different naming conventions,
  num2str(exptMeta.ratT.ratnums(r)) '*_' spectype '_' ...   % e.g., phases vs. abbr, 'waveletTFApowspctrm' vs. 'wavTFApow'
  strrep(num2str(wMult),'.','_') 'x_tfRidge.mat']);

if numel(listing) ~= sum(exptMeta.expected(1:3))
  warning('unexpected # of matching files - verify whether any are missing or duplicated')
  keyboard
end

%% import operant data



end

