function [dataout] = rmvlargefields_TEM(datain, expected)
% RMVLARGEFIELDS_TEM identifies and removes the largest unexpected subfields of
%   a nested structure and from all cells, e.g., for use with FieldTrip dataout
%   with many nested cfg.previous's, including those with multiple inputs.  If
%   the input is a filename, it will be loaded, processed, and resaved using the
%   same filename and variable name.
%
% written 4/26/17 by Teresa E. Madsen, Ph.D.

if ischar(datain)
  filename = datain;
  S = load(filename);
  varname = fieldnames(S);
  datain = S.(varname{1});
end

if nargin < 2 || isempty(expected)
  expected = {'cfg','previous'};  % defaults
end

dataout = datain;
stop = false;   % flag to stop when subfields get small enough or after removing a field
if isstruct(dataout) && isfield(dataout,'cfg')
  tmp = dataout.cfg;     % skip top level so we don't lose the actual data!
  fullstr = 'dataout.cfg';
else
  tmp = dataout;         % temp copy of the current level of analysis
  fullstr = 'dataout';   % points to current tmp in full dataout structure
end
if isstruct(tmp) && isfield(tmp,'previous')  
    tmp = tmp.previous;   % skip 1 more level to avoid most important metadata
    fullstr = [fullstr '.previous'];
end    

while ~stop
  if isstruct(tmp)
    [dataout, tmp, fullstr, stop] = rmvbiggestfield(dataout, tmp, fullstr, expected);
  elseif iscell(tmp)
    for c = 1:numel(tmp)
      cellstr = [fullstr '{' num2str(c) '}'];
      tmpfield = tmp{c};
      if isstruct(tmpfield)   % don't need the other outputs because we won't be digging any deeper
        % remove largest subfield, even if expected - these multi-file merge
        % points are what cause the cfg history to expand exponentially, and
        % earlier steps will be preserved in those files anyway
        [dataout] = rmvbiggestfield(dataout, tmpfield, cellstr, {});
      else
        dataout = rmvfield(dataout, tmpfield, cellstr);
      end
    end
    stop = true;
  else  % end of nested structure
    dataout = rmvfield(dataout, tmp, fullstr);
    stop = true;
  end   % if isstruct or iscell or neither
end   % while ~stop
  
if isequaln(datain, dataout)
  warning(['No changes made - stopped at ' fullstr])
elseif exist('filename','var') && exist('varname','var')  % if loaded from file
  disp(['Saving ' varname{1} ' to ' filename])        % save back to same file
  eval([varname{1} ' = dataout;'])                    % with same variable name
  save(filename, varname{1})
end

end   % main function

%% subfunction:  find largest field of the structure and remove it if unexpected
% if the fieldname matches one of the expected values, just reduce tmp to that
% lower substructure and append its name to the fullstr pointer

function [dataout, tmp, fullstr, stop] = rmvbiggestfield(dataout, tmp, fullstr, expected)
stop = false;
while ~stop && isstruct(tmp)
  fields = fieldnames(tmp);
  bytes = zeros(size(fields));
  for f = 1:numel(fields)
    tmpfield = tmp.(fields{f});   %#ok<NASGU> passed as string
    S = whos('tmpfield');
    bytes(f) = S.bytes;
  end
  [~,I] = max(bytes);
  fullstr = [fullstr '.' fields{I}];  %#ok<AGROW> % append largest field to full dataout pointer
  if ~ismember(fields{I}, expected)   % if unexpected fieldname
    [dataout] = rmvfield(dataout, tmp.(fields{I}), fullstr);
    stop = true;
  end
  tmp = eval(fullstr);  % reduce current substructure to largest field (or replacement string)
end
end

%% subfunction:  replace field with short text description

function [dataout] = rmvfield(dataout, tmpfield, fullstr) %#ok<INUSL> called in string
S = whos('tmpfield');
desc = ['removed: ~' num2str(S.bytes,'%.1g') ' byte ' ...
  strjoin(strsplit(num2str(S.size)),'x') ' ' S.class];
if S.bytes > 64 && ...  % larger than the string to replace it!
    input(['okay to replace ' fullstr ' with ''' desc '''?  (1/0)  '])  % yes/no
  eval([fullstr ' = ''' desc ''';']);  % replace field with small string
end
end