%% find script/function dependencies

scriptname = 'LizAnn_ArtReject.m';

[fList,pList] = matlab.codetools.requiredFilesAndProducts(scriptname);

dependencies = table(cell(numel(fList),1), cell(numel(fList),1), ...
  cell(numel(fList),1), cell(numel(fList),1), ...
  'VariableNames', {'Path','Repo','Folder','Filename'});

for f = 1:numel(fList)
  fileparts = split(fList{f},filesep);
  if numel(fileparts) < 7
    dependencies.Path(f) = join(fileparts(1:end-1),filesep);
  else
    dependencies.Path(f) = join(fileparts(1:5),filesep);
    dependencies.Repo(f) = fileparts(6);
    if numel(fileparts) > 7
      dependencies.Folder(f) = join(fileparts(7:end-1),filesep);
    end
  end
  dependencies.Filename(f) = fileparts(end);
end

