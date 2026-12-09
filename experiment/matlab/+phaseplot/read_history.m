function data = read_history(file,varargin)
% Read either residual column spelling using the current field names.
data = readtable(file,varargin{:});
oldNames = ["R_J","reconstruction_R_J"];
newNames = ["R_h","reconstruction_R_h"];
for i = 1:numel(oldNames)
    names = data.Properties.VariableNames;
    if ismember(oldNames(i),names) && ~ismember(newNames(i),names)
        data = renamevars(data,oldNames(i),newNames(i));
    end
end
end
