function [data] = rmvlargefields_TEM(data, expected)
% RMVLARGEFIELDS_TEM identifies and removes the largest unexpected subfields of
%   a nested structure and from all cells, e.g., for use with FieldTrip data
%   with many nested cfg.previous's, including those with multiple inputs.
%
% written 4/26/17 by Teresa E. Madsen, Ph.D.

if nargin < 2 || isempty(expected)
  expected = {'cfg','previous'};  % defaults
end

stop = false;   % flag to stop when subfields get small enough
cfg = data;   % temp copy of the current level of analysis
fullstr = 'data';   % points to where current cfg belongs in full data structure

while ~stop
  if isstruct(cfg)
    [cfg, fullstr, data, stop] = rmvbiggestfield(cfg, fullstr, data, expected);
  elseif iscell(cfg)
    [cfg, fullstr, data] = loopthrucells(cfg, fullstr, data, expected);
  else  % end of nested structure
    eval([fullstr ' = ''removed'';']);  % replace current field with the word removed
    break
  end   % if isstruct or iscell or neither
end   % while true, i.e., until break
end   % main function

%% subfunction:  find largest field of the structure and remove it if unexpected
% if the fieldname matches one of the expected values, just reduce cfg to that
% lower substructure and append its name to the fullstr pointer

function [cfg, fullstr, data, stop] = rmvbiggestfield(cfg, fullstr, data, expected)
stop = false;
fields = fieldnames(cfg);
bytes = zeros(size(fields));
for f = 1:numel(fields)
  tmpfield = cfg.(fields{f});   %#ok<NASGU> passed as string
  S = whos('tmpfield');
  bytes(f) = S.bytes;
end
[maxb,I] = max(bytes);
if maxb < 64  % small enough not to bother going any deeper into the subfields
  stop = true;
  return  % to invoking function
end
fullstr = [fullstr '.' fields{I}];  % append largest field to full data pointer
if ~ismember(fields{I}, expected)   % if unexpected fieldname,
  tmpfield = cfg.(fields{I});   %#ok<NASGU> passed as string
  S = whos('tmpfield');
  desc = ['removed: ~' num2str(S.bytes,'%.1g') ' byte ' ...
    num2str(S.size,'%ux%u') ' ' S.class];
  eval([fullstr ' = ''' desc ''';']);  % replace largest field with small string
end
cfg = eval(fullstr);  % reduce current substructure to largest field
end

%% subfunction:  loop through all cells

function [cfg, fullstr, data] = loopthrucells(cfg, fullstr, data)
for c = 1:numel(cfg)
  cellstr = [fullstr '{' num2str(c) '}'];
  tmpfield = cfg{c};
  if isstruct(tmpfield)  % don't worry about expected fields, just remove the largest & stop
    [~, ~, data] = rmvbiggestfield(tmpfield, cellstr, data, {});
  else
    S = whos('tmpfield');
    desc = ['removed: ~' num2str(S.bytes,'%.1g') ' byte ' ...
      num2str(S.size,'%ux%u') ' ' S.class];
    eval([cellstr ' = ''' desc ''';']);  % replace with small string
  end
end
end