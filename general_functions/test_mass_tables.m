%% test_mass_tables.m
% * This function checks the two atomic mass tables, in atomic_mass.m and
% * mass_atom.m, against the invariants they are meant to hold.
% * The tables are literal arrays inside those two functions, so this test
% * reads the files that are actually on the Matlab path, with which(), and
% * checks the numbers as written rather than as returned. A bad entry shows
% * up in the source before it ever reaches an atom struct.
% * Three things are checked:
% *   1. Every mass carries at most 4 decimals. The values are IUPAC/CIAAW
% *      standard atomic weights, abridged where an element has an interval,
% *      and none of them needs a 5th decimal. Keeping to 4 means callers can
% *      round to 4 decimals without changing anything, so no rounding has to
% *      be done at point of use.
% *   2. The two tables agree with each other on every shared symbol. They
% *      had drifted apart on Cd, Li and Zn, which is the kind of thing that
% *      goes unnoticed because each table is correct on its own.
% *   3. Neither table lists a symbol twice, since the lookups take the first
% *      match and a duplicate would silently shadow the later entry.
%
%% Version
% 3.0.2
%
%% Contact
% Please report problems/bugs to michael.holmboe@umu.se
%
%% Examples
% # test_mass_tables
% # ok = test_mass_tables

%% See also
% # <atomic_mass.html atomic_mass>
% # <mass_atom.html mass_atom>
%
function ok = test_mass_tables()

files = {'atomic_mass', 'mass_atom'};
maxdec = 4;
tables = cell(1,numel(files));
ok = true;

for f = 1:numel(files)
    p = which(files{f});
    if isempty(p)
        fprintf('FAIL  %s is not on the Matlab path\n', files{f});
        ok = false;
        return
    end
    [tables{f}, dup] = read_table(p);
    syms = tables{f}.keys;

    % 1. at most maxdec decimals
    bad = {};
    for k = 1:numel(syms)
        s = tables{f}(syms{k});
        if numel(s.dec) > maxdec
            bad{end+1} = sprintf('%s=%s', syms{k}, s.str); %#ok<AGROW>
        end
    end
    if isempty(bad)
        fprintf('ok    %-13s %3i entries, all within %i decimals\n', ...
            files{f}, numel(syms), maxdec);
    else
        fprintf('FAIL  %-13s %i entries exceed %i decimals: %s\n', ...
            files{f}, numel(bad), maxdec, strjoin(bad, ', '));
        ok = false;
    end

    % 3. no duplicate symbols
    if isempty(dup)
        fprintf('ok    %-13s no duplicate symbols\n', files{f});
    else
        fprintf('FAIL  %-13s duplicate symbols: %s\n', files{f}, strjoin(dup, ', '));
        ok = false;
    end
end

% 2. the two tables agree with each other
shared = intersect(tables{1}.keys, tables{2}.keys);
mism = {};
for k = 1:numel(shared)
    a = tables{1}(shared{k});
    b = tables{2}(shared{k});
    if a.val ~= b.val
        mism{end+1} = sprintf('%s: %s vs %s', shared{k}, a.str, b.str); %#ok<AGROW>
    end
end
if isempty(mism)
    fprintf('ok    both tables agree on all %i shared symbols\n', numel(shared));
else
    fprintf('FAIL  %i symbols differ between the tables: %s\n', ...
        numel(mism), strjoin(mism, ', '));
    ok = false;
end

if ok
    fprintf('\ntest_mass_tables passed\n');
else
    fprintf('\ntest_mass_tables FAILED\n');
end

if nargout == 0
    clear ok
end

end

function [tbl, dup] = read_table(path)
% Pull the "<mass> 'Name' 'Sym' <Z> ;..." rows out of a mass table file.
% The files are latin-1, so read them as bytes and convert, rather than
% letting fileread guess an encoding.
fid = fopen(path, 'r', 'n', 'ISO-8859-1');
txt = fread(fid, inf, '*char')';
fclose(fid);

tok = regexp(txt, '(?m)^\s*([\d.]+)\s+''[A-Za-z]+''\s+''([A-Za-z]{1,2})''\s+\d+\s*;', 'tokens');

tbl = containers.Map('KeyType','char','ValueType','any');
dup = {};
for i = 1:numel(tok)
    str = tok{i}{1};
    sym = tok{i}{2};
    if isKey(tbl, sym)
        dup{end+1} = sym; %#ok<AGROW>
        continue
    end
    parts = strsplit(str, '.');
    if numel(parts) > 1
        dec = parts{2};
    else
        dec = '';
    end
    tbl(sym) = struct('str', str, 'val', str2double(str), 'dec', dec);
end
dup = unique(dup);
end
