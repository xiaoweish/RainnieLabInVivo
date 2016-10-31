%% load Katie's FNIR data and export to Excel

clearvars; close all; clc;  % start with a clean slate

fS_Exported_all_TEC; % filename can't have anything but letters, numbers, and underscores

%% collect variable info & identify data matrices

vars = whos;  % all variables in workspace
numv = find(strcmp('double',{vars(:).class}));  % row #s for numerical data
sizs = vertcat(vars(numv).size);  % sizes of numerical variables
isdm = sizs(:,2) > 1;   % t/f: is data matrix (of numerical variables)
matv = numv(isdm);   % row #s of matrix variables (data)

if sum(sizs(isdm,1)) ~= sum(sizs(~isdm,1))
  error('number of data & time points are not equal')
end

%% loop through each data variable, creating table

data = table;

for dm = matv
  dmname = vars(dm).name;     % variable name for this data matrix
  eval(['label0 = ' dmname '_label0; label1 = ' dmname ...
    '_label1; label2 = ' dmname '_label2;']);   % corresponding labels
  dmtimv = strrep(dmname, 'Block', 'Time');     % variable name for time
  eval(['time = ' dmtimv ';']);   % timestamps for each data point
  eval(['opt = ' dmname ';']);   % optode data matrix
  if length(time) ~= length(opt)
    error('number of data & time points are not equal')
  end
  data = [data; repmat(cell2table({dmname,label0,label1,label2}),size(time)) ...
    table(time) array2table(opt)];
end

%% export table to Excel format

writetable(data,'S:\Katie\KatiesFNIRdata.xlsx')