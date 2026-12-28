function rspec_plant(src_csv, dst_csv, row, changes)
%RSPEC_PLANT  Copy of a CSV file with one wrong row, to be shown to a gate (RSPEC).
%
%  rspec_plant(src_csv, dst_csv, row, changes)
%
%  row      number of the data row to change (the header is not counted)
%  changes  k x 2 cell array {column, new}. new is the text to write, or
%           '#last' to change the last digit of the number, or '#next' to add 1
%
%  Raises an error if a column is missing, if a cell keeps its text, or if the
%  copy does not differ from the source in exactly one line. The source is only
%  read. Not run by the session that wrote it (N6).

txt   = strrep(fileread(src_csv), char(13), '');
lines = regexp(txt, '\n', 'split');
names = regexp(lines{1}, ',', 'split');
assert(row >= 1 && numel(lines) > row && ~isempty(lines{row + 1}), ...
    'rspec_plant: %s has no data row %d.', src_csv, row);
cells = regexp(lines{row + 1}, ',', 'split');
for i = 1:size(changes, 1)
    j = find(strcmp(names, changes{i, 1}));
    assert(numel(j) == 1, 'rspec_plant: column %s does not stand exactly once in %s.', ...
        changes{i, 1}, src_csv);
    old = cells{j};
    switch changes{i, 2}
        case '#last'
            new = other_last_digit(old);
        case '#next'
            new = sprintf('%.17g', str2double(old) + 1);
        otherwise
            new = changes{i, 2};
    end
    assert(~strcmp(old, new), 'rspec_plant: column %s of row %d already holds %s.', ...
        changes{i, 1}, row, new);
    cells{j} = new;
end
out          = lines;
out{row + 1} = strjoin(cells, ',');
fid = fopen(dst_csv, 'w');
assert(fid ~= -1, 'rspec_plant: cannot open %s.', dst_csv);
fprintf(fid, '%s', strjoin(out, char(10)));
fclose(fid);

% ---- the change has landed, and nothing else has changed -------------------
back = regexp(strrep(fileread(dst_csv), char(13), ''), '\n', 'split');
assert(numel(back) == numel(lines) && sum(~strcmp(back, lines)) == 1, ...
    'rspec_plant: %s does not differ from its source in exactly one line.', dst_csv);
end  % rspec_plant


function s = other_last_digit(s)
%OTHER_LAST_DIGIT  The last digit of the mantissa of a number replaced.
e = regexp(s, '[eE]', 'once');
if isempty(e)
    e = numel(s) + 1;
end
j = find(s(1:e-1) >= '0' & s(1:e-1) <= '9', 1, 'last');
assert(~isempty(j), 'rspec_plant: %s is not a number.', s);
s(j) = char('0' + mod(s(j) - '0' + 1, 10));
end
