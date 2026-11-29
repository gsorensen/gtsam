function tex_write(folder, name, tex)
%TEX_WRITE Write the text tex to folder/name (the folder is made if needed).
if ~exist(folder, 'dir')
    mkdir(folder);
end
file = fullfile(folder, name);
fid = fopen(file, 'w');
fwrite(fid, tex, 'char');
fclose(fid);
fprintf('wrote %s\n', file);
end
