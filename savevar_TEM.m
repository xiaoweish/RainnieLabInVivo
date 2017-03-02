function savevar_TEM(filename,varname)
% SAVEVAR_TEM is a helper function modified (3/2/17 by Teresa E. Madsen)
% from \fieldtrip\utilities\private\savevar.m (C) 2017, Robert Oostenveld

assert(ischar(filename), 'file name should be a string');
assert(ischar(varname), 'variable name should be a string');

fprintf('writing ''%s'' to file ''%s''\n', varname, filename);

s = whos(varname);

% if variable < ~500 MB, store it in old (uncompressed) format, which is
% faster
if (s.bytes < 500000000)
  save(filename, varname, '-v6');
else
  save(filename, varname, '-v7.3');
end

end

