function T = pp_read(csv)
%PP_READ Read a result CSV with the column names kept as they are.
T = readtable(csv, 'VariableNamingRule', 'preserve', 'FileType', 'text');
end
