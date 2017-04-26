function [data] = rmvlargefields_TEM(data, expected)
% RMVLARGEFIELDS_TEM identifies and removes the largest unexpected subfields of
%   a nested structure and from all cells, e.g., for use with FieldTrip data
%   with many nested cfg.previous's, including those with multiple inputs.  If
%   the input is a filename, it will be loaded, processed, and resaved using the
%   same filename and variable name.
%
% written 4/26/17 by Teresa E. Madsen, Ph.D.

if ischar(data)
  filename = data;
  S = load(filename);
  varname = fieldnames(S);
  data = S.(varname{1});
end

if nargin < 2 || isempty(expected)
  expected = {'cfg','previous'};  % defaults
end

stop = false;   % flag to stop when subfields get small enough
if isstruct(data) && isfield(data,'cfg')
  cfg = data.cfg;     % skip top level so we don't lose the actual data!
  fullstr = 'data.cfg';
else
  cfg = data;         % temp copy of the current level of analysis
  fullstr = 'data';   % points to where current cfg belongs in full data structure
end
if isstruct(cfg) && isfield(cfg,'previous')  % skip 1 more level so we don't accidentally lose anything important
    cfg = cfg.previous;
    fullstr = [fullstr '.previous'];
end    

while ~stop
  if isstruct(cfg)
    [data, cfg, fullstr, stop] = rmvbiggestfield(data, cfg, fullstr, expected);
  elseif iscell(cfg)
    for c = 1:numel(cfg)
      cellstr = [fullstr '{' num2str(c) '}'];
      tmpfield = cfg{c};
      if isstruct(tmpfield)  % don't worry about expected fields, just remove the largest & stop
        data = rmvbiggestfield(data, tmpfield, cellstr, {});
      else
        data = rmvfield(data, tmpfield, cellstr);
      end
    end
    stop = true;
  else  % end of nested structure
    data = rmvfield(data, cfg, fullstr);
    stop = true;
  end   % if isstruct or iscell or neither
end   % while true, i.e., until break

if exist('filename','var') && exist('varname','var')
  disp(['Saving ' varname{1} ' to ' filename])
  eval([varname{1} ' = data;'])
  save(filename, varname{1})
end

end   % main function

%% subfunction:  find largest field of the structure and remove it if unexpected
% if the fieldname matches one of the expected values, just reduce cfg to that
% lower substructure and append its name to the fullstr pointer

function [data, cfg, fullstr, stop] = rmvbiggestfield(data, cfg, fullstr, expected)
stop = false;
fields = fieldnames(cfg);
bytes = zeros(size(fields));
for f = 1:numel(fields)
  tmpfield = cfg.(fields{f});   %#ok<NASGU> passed as string
  S = whos('tmpfield');
  bytes(f) = S.bytes;
end
[~,I] = max(bytes);
fullstr = [fullstr '.' fields{I}];  % append largest field to full data pointer
if ~ismember(fields{I}, expected)   % if unexpected fieldname,
  tmpfield = cfg.(fields{I});
  [data, stop] = rmvfield(data, tmpfield, fullstr);
end
cfg = eval(fullstr);  % reduce current substructure to largest field
end

%% subfunction:  replace field with short text description

function [data, stop] = rmvfield(data, tmpfield, fullstr) %#ok<INUSL> called in string
stop = false;
S = whos('tmpfield');
if S.bytes < 64 	% may be smaller than the string to replace it!
  stop = true; 	% no need to dig deeper into the substructure
  return  % to invoking function
end
desc = ['removed: ~' num2str(S.bytes,'%.1g') ' byte ' ...
  num2str(S.size,'%ux%u') ' ' S.class];
eval([fullstr ' = ''' desc ''';']);  % replace field with small string
end