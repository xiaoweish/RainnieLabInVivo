function [Sprop] = destruct_TEM(S)
%DESTRUCT_TEM describes the contents of a structure
%   Input:  any structure
%   Output: nonscalar structure containing each field's name, size, etc. as
%           output by the "whos" function, plus a flag for numeric

assert(isstruct(S),'input must be a structure')
fnames = fieldnames(S);
isnum = cell(size(fnames));
for f = 1:numel(fnames)
  isnum{f} = isnumeric(S.(fnames{f}));
  eval(['tmpf' num2str(f) ' = S.(fnames{f});'])
end
Sprop = whos('tmpf*');
[Sprop.name] = fnames{:};
[Sprop.numeric] = isnum{:};
end

