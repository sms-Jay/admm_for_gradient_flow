function data = read_order2_fields(filename)
%READ_ORDER2_FIELDS Read snapshots written by the C++ BDF2 executable.
fid = fopen(filename, 'rb');
if fid < 0
    error('Cannot open %s', filename);
end
cleanup = onCleanup(@() fclose(fid));
magic = char(fread(fid, 7, '*char')');
if ~strcmp(magic, 'MBEBDF2')
    error('Invalid order-two snapshot file.');
end
data.dimension = fread(fid, 1, 'uint32=>double');
data.nx = fread(fid, 1, 'int32=>double');
data.ny = fread(fid, 1, 'int32=>double');
if data.dimension == 3
    data.nz = fread(fid, 1, 'int32=>double');
elseif data.dimension == 2
    data.nz = 1;
else
    error('Unsupported spatial dimension.');
end
count = data.nx * data.ny * data.nz;
data.step = [];
data.time = [];
data.u = {};
while true
    step = fread(fid, 1, 'int32=>double');
    if isempty(step)
        break;
    end
    time = fread(fid, 1, 'double=>double');
    values = fread(fid, count, 'double=>double');
    if isempty(time) || numel(values) ~= count
        error('Incomplete order-two snapshot record.');
    end
    data.step(end+1, 1) = step;
    data.time(end+1, 1) = time;
    if data.dimension == 2
        data.u{end+1, 1} = reshape(values, data.ny, data.nx);
    else
        data.u{end+1, 1} = permute(reshape(values, data.nz, data.ny, data.nx), [3 2 1]);
    end
end
end
