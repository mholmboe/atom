%% write_minff_itp.m
% * This script creates and prints a gromacs .itp file
% * Works for minff.
% * The variables explicit_bonds|explicit_angles (1/0) on that are set
% * between lines ~50-120 for each specific forcefield, determines if the
% * bond and angle terms are added to the .itp file.
% *
% * Only the O-H bonds are written by default. The three edge metal-O bonds
% * that min.ff/ffbonded.itp parameterizes, Alo-Oalh, Alo-Oalhh and
% * Sit-Osih, are added by passing the option 'MO_bonds',1. Note that a bond
% * also excludes that nonbonded metal-O pair when nrexcl=1.
% *
% * In the examples below, the first cutoff (1.25) represents max bond
% * distance to any H. The second cutoff (2.45) represents the max bond
% * distance between any non-H atomtypes, like Si-O.
% * Additional commands governing the selection of bonds/angles can be
% * found on lines ~140-175, and 180-200 for angles
%
%% Version
% 3.0.2
%
%% Contact
% Please report problems/bugs to michael.holmboe@umu.se
%
%% Examples
% # write_minff_itp(atom,Box_dim,filename) % Basic input arguments
% # write_minff_itp(atom,Box_dim,filename,1.25,2.45,'minff','opc3') % To set cut off limits for H-bonds and all angles.
% # write_minff_itp(atom,Box_dim,filename,'MO_bonds',1) % To also write the edge metal-O bonds

%% See also
% # <bond_angle_atom.html bond_angle_atom>
% # <charge_atom.html charge_atom>
% # <charge_minff_atom.html charge_minff_atom>
% # <mass_atom.html mass_atom>
% # <write_minff_lmp.html write_minff_lmp>
%
function write_minff_itp(atom,Box_dim,filename,varargin)

KANGLE=500;

format long
nAtoms=size(atom,2);

if regexp(filename,'.itp') ~= false
    filename = filename;
else
    filename = strcat(filename,'.itp');
end

%% Optional metal-O bonds
% minff holds a mineral together with nonbonded interactions, and only three
% metal-O bonds have a stretch term in min.ff/ffbonded.itp, all of them on
% edges: Alo-Oalh, Alo-Oalhh and Sit-Osih. They are left out unless asked
% for, because adding a bond also makes Gromacs exclude that nonbonded
% metal-O pair when nrexcl=1, which changes the structure, not only its
% stiffness. Only the O-H bonds are written by default.
MO_bonds=0;
MO_ind=find(strcmpi(varargin,'MO_bonds'));
if numel(MO_ind)>0
    if numel(varargin)>MO_ind(1)
        MO_bonds=varargin{MO_ind(1)+1};
        varargin(MO_ind(1):MO_ind(1)+1)=[];
    else
        MO_bonds=1; % 'MO_bonds' given as a flag, without a value
        varargin(MO_ind(1))=[];
    end
end
nargin_opt=3+numel(varargin); % nargin with the MO_bonds option taken out

if nargin_opt > 3
    maxrshort=varargin{1}
    maxrlong=varargin{2}
else
    maxrshort=1.25;
    maxrlong=2.45;
end

if nargin_opt>5
    ffname=varargin{3}
    if nargin_opt>6
        watermodel=varargin{4}
    else
        disp('Unknown watermodel, will try OPC3')
        watermodel='OPC3'
    end
end
disp('Forcefield not stated, will make some assumptions then...')
ffname='minff';
watermodel='OPC3'; % SPC/E, depreceated
Atom_labels=unique([atom.type])
atom = mass_atom(atom);
% assignin('caller','atom_itp',atom);
% Masses=[];
% for i=1:size(Atom_labels,2)
%     ind=find(strcmpi([atom.type],Atom_labels(i)))
%     Masses(i)=[atom(ind(i)).mass];
% end

if ~isfield(atom,'charge')
%	atom=charge_minff_atom(atom,Box_dim,{'Al' 'Alo' 'Alt' 'Ale' 'Tio' 'Feo3' 'Fet3' 'Fee3' 'Feo2' 'Fet2' 'Fee2' 'Fs' 'Na' 'K' 'Cs' 'Mgo' 'Mgh' 'Mge' 'Cao' 'Cah' 'Sit' 'Si' 'Sio' 'Site' 'Lio' 'H'},[1.782 1.782 1.782 1.985 2.48 1.5 1.5 1.75 1.184 1.184 1.32 -0.76 1 1 1 1.562 1.74 1.635 1.66 1.52 1.884 1.884 1.884 2.413 0.86 0.4]);
    atom=charge_minff_atom(atom,Box_dim,{'Al' 'Alo' 'Alt' 'Ale' 'Tio' 'Feo3' 'Fet3' 'Fee3' 'Feo2' 'Fet2' 'Fee2' 'Fs' 'Na' 'K' 'Cs' 'Mgo' 'Mgh' 'Mge' 'Cao' 'Cah' 'Ca' 'Cl' 'Sit' 'Si' 'Sio' 'Site' 'Lio' 'H'},[1.782 1.782 1.782 1.985 2.48 1.5 1.5 1.75 1.184 1.184 1.32 -0.76 1 1 1 1.562 1.74 1.635 1.66 1.52 2 -1 1.884 1.884 1.884 2.413 0.86 0.4]);
end
Total_charge=sum([atom.charge])
round2dec(Total_charge,6)
%         pause
nrexcl=1; % See the gromacs manual
disp('Will write..')
explicit_bonds = 0
explicit_angles = 1


%% Find atomtype specific indexes

ind_Hneighbours = find(~cellfun(@isempty,regexpi([atom.type],'h')));
ind_H=find(strncmpi([atom.type],{'H'},1));
ind_O=find(strncmpi([atom.type],{'O'},1));
ind_Osih=find(strncmpi([atom.type],{'Osih'},4));
ind_Alhh=find(strncmpi([atom.type],{'Oalhh'},5));
ind_Mghh=find(strncmpi([atom.type],{'Omhh'},4));
ind_Fehh=find(strncmpi([atom.type],{'Ofehh'},5));
ind_Oh=intersect(ind_O,ind_Hneighbours);
ind_Al=find(strncmpi([atom.type],'Al',2));
ind_Al=find(strcmp([atom.type],'Al'));
ind_Mgo=find(ismember([atom.type],{'Mgo' 'Mgh'}));
ind_Si=find(strncmpi([atom.type],{'Si'},2));
ind_Oct=sort([ind_Al ind_Mgo]);
ind_Edge=unique([ind_H ind_Alhh ind_Mghh ind_Fehh ind_Osih]);

Bond_index=[];Angle_index=[];
atom = bond_angle_atom(atom,Box_dim,maxrshort,maxrlong);


%     %% To only keep bonds to atoms also bonded to H's, uncomment the next four lines
%     disp('Keeping only bonds with H')
%     [h_row,h_col]=ind2sub(size(Bond_index),find(ismember(Bond_index,ind_Hneighbours)));
%     Bond_index=Bond_index(h_row,:);
%     nBonds=size(Bond_index,1);

%% To only keep bonds to H's, uncomment the next three lines
%     [H_row,H_col]=ind2sub(size(Bond_index),find(ismember(Bond_index,ind_H)));
%     Bond_index=Bond_index(H_row,:);
%     nBonds=size(Bond_index,1);

%     %% Keep the O-H bonds, and the edge metal-O bonds only if asked for
if MO_bonds == 1
    disp('Keeping bonds with H or edge-O, i.e. including the minff metal-O bonds')
    [h_row,h_col]=ind2sub(size(Bond_index),find(ismember(Bond_index,ind_Edge)));
else
    disp('Keeping only bonds with H. Pass ''MO_bonds'',1 to add the minff metal-O bonds')
    [h_row,h_col]=ind2sub(size(Bond_index),find(ismember(Bond_index,ind_H)));
end
Bond_index=Bond_index(h_row,:);

%% To only keep bonds between Osih - H, uncomment the next four lines
%     disp('Keeping only bonds with H')
%     [h_row,h_col]=ind2sub(size(Bond_index),find(ismember(Bond_index,ind_Osih)));
%     Bond_index=Bond_index(h_row,:);
%     nBonds=size(Bond_index,1);

%     %% To remove bonds with 'Al'
%     [Al_row,Al_col]=ind2sub(size(Bond_index),find(ismember(Bond_index,ind_Al)));
%     Bond_index(Al_row,:)=[];
%     nBonds=size(Bond_index,1);

%     %% To remove bonds with 'Si'
%     [Si_row,Si_col]=ind2sub(size(Bond_index),find(ismember(Bond_index(:,2),ind_Si)));
%     Bond_index(Si_row,:)=[];
%     nBonds=size(Bond_index,1);

%    %% To remove bonds larger than certain rmin, uncomment next two lines
%     rm_ind=find(Bond_index(:,3)>1.25);
%     Bond_index(rm_ind,:)=[];
%     nBonds=size(Bond_index,1);


[Y,I]=sort(Bond_index(:,1));
Bond_index=Bond_index(I,:);
Bond_index = unique(Bond_index,'rows','stable');

% if strncmpi(ffname,'minff',5)
disp('Keeping all angles with O... ')
%     disp('What to do with edge angles with Al')
%     disp('Removing angles with Al')
%     [Al_row,Al_col]=ind2sub(size(Angle_index),find(ismember(Angle_index,ind_Al)));
%     Angle_index(Al_row,:)=[];
%     % To remove angles with 'Si'
%     Si_ind=find(strcmp(XYZ_labels(:,1),'Si'));
%     [Si_row,Si_col]=ind2sub(size(Angle_index),find(ismember(Angle_index(:,2),Si_ind)));
%     Angle_index(Si_row,:)=[];
% %% Extra stuff
%     Angle_index
%     rm_ind=find(Angle_index(:,4)>150|Angle_index(:,4)<60);
%     Angle_index(rm_ind,:)=[];
%     [Y,I]=sort(Angle_index(:,2));
%     Angle_index=Angle_index(I,:);
%     Angle_index = unique(Angle_index,'rows','stable');
% end

%
file_title = 'Gromacs awesome itp file'; % Header in output file
molecule_name = char([atom(1).resname]); % molecule name
Atom_label = unique([atom.type]);

% Get the current date and time formatted as desired
timestamp = datestr(now, 'yyyy-mm-dd HH:MM:SS');

fid = fopen(filename, 'wt'); % open a text file that we can write into

fprintf(fid, '%s % s\n',';',file_title);
fprintf(fid, '; File generated by the atom Toolbox in MATLAB at %s\n', timestamp);
fprintf(fid, '%s % s\n',';',strcat("Structure with ",num2str(size(atom,2))," atoms, ",num2str(size(Bond_index,1)),", bonds and ",num2str(size(Angle_index,1))," angles"));
fprintf(fid, '\n');
fprintf(fid, '%s\n','[ moleculetype ]');
fprintf(fid, '%s % s\n',';','molname   nrexcl');
% fprintf(fid, '%s       %d\n',strrep(molecule_name(1:3),'.itp',''),nrexcl);
fprintf(fid, '%s       %d\n',molecule_name(1:3),nrexcl);
fprintf(fid, '\n');
fprintf(fid, '%s\n','[ atoms ]');
fprintf(fid, '%s\n','; id   attype  resnr resname  atname   cgnr  charge      mass');

Atom_label_ID=ones(size(atom,2),1);
for i = 1:nAtoms
    if sum(ismember(Atom_label,[atom(i).type])) > 0
        Atom_label_ID(i,1)=find(ismember(Atom_label,[atom(i).type])==1);
    end

    if isfield(atom,'mass')
        Atoms_data(i,:) = {i, char([atom(i).fftype]),[atom(i).molid],molecule_name(1:3),char([atom(i).type]),i, round2dec([atom(i).charge],6),[atom(i).mass]};
    end
    fprintf(fid, '%-4i%6s%8i%8s%8s%8i\t% 8.6f\t% 8.6f\n', Atoms_data{i,:});
end

fprintf(fid, '\n');
fprintf(fid, '[ bonds ] \n');
fprintf(fid, '%s\n','; i    j    type');

count_b = 1;
n_default_bonds=0; % Bonds written without parameters, see the comment below
bondtype=1; % Gromacs bond type. 1 means harmonic bond, k(r-ro)^2, see manual.
% explicit_bonds = 0;
while count_b <= size(Bond_index,1)
    if explicit_bonds == 1
        fftype_i=strtrim(char([atom(Bond_index(count_b,1)).fftype]));
        fftype_j=strtrim(char([atom(Bond_index(count_b,2)).fftype]));
        bond_pair=sort({fftype_i fftype_j});
        % Bond parameters as listed in the [ bondtypes ] section of
        % min.ff/ffbonded.itp. Pairs that are not listed there have no stretch
        % term in minff, and are written below without any parameters so that
        % Gromacs takes b0 and kb from the [ bondtypes ] defaults. An explicit
        % kb=0, which is what this writer used to print, instead overrides
        % those defaults and silently removes the stretch term of the
        % Alo-Oalh, Alo-Oalhh and Sit-Osih bonds.
        r=[]; kb=[];
        if sum(ismember(Bond_index(count_b,1:2),ind_H))>0
            r=0.09572; % 0.09789;
            kb=441050; % 463700;
        elseif isequal(bond_pair,{'Alo' 'Oalh'})||isequal(bond_pair,{'Alo' 'Oalhh'})
            r=0.195;
            kb=251040; % Al(oct) to edge hydroxyl O
        elseif isequal(bond_pair,{'Osih' 'Sit'})
            r=0.160;
            kb=251040; % silanol Si-O
        end
        % Normal
        if isempty(kb)
            n_default_bonds=n_default_bonds+1;
            Bond_order(count_b,:)= {Bond_index(count_b,1), Bond_index(count_b,2), bondtype, Bond_index(count_b,3)/10, NaN, ';', fftype_i, fftype_j};
            fprintf(fid, '%-5i\t%-5i\t%-5i\t%s\t%-8.4f\t%s-%s\n', Bond_index(count_b,1), Bond_index(count_b,2), bondtype, ';', Bond_index(count_b,3)/10, fftype_i, fftype_j);
        else
            Bond_order(count_b,:)= {Bond_index(count_b,1), Bond_index(count_b,2), bondtype, r, kb, ';', fftype_i, fftype_j};
            fprintf(fid, '%-5i\t%-5i\t%-5i\t%-8.4f\t%-8.4f\t%s\t%s-%s\n', Bond_order{count_b,:});
        end

        % Custom
        %                 Bond_order(count_b,:)= {Bond_index(count_b,1), Bond_index(count_b,2), 10, r*.95, r*1.05, r*1.05+.01 , kb, ';',strtrim(char([atom(Bond_index(count_b,1)).type])), strtrim(char([atom(Bond_index(count_b,2)).type]))};
        %                 fprintf(fid, '%-5i\t%-5i\t%-5i\t%-8.4f\t%-8.4f\t%-8.4f\t%-8.4f\t%s\t%s-%s\n', Bond_order{count_b,:});
        %                 fprintf(fid, '%-5i %-5i %-5i %-8.4f %-8.4f %s %s-%s\n', Bond_order{count_b,:});
        count_b = count_b + 1;
    else
        Bond_order(count_b,:)= {Bond_index(count_b,1), Bond_index(count_b,2), bondtype, ';', Bond_index(count_b,3)/10, strtrim(char([atom(Bond_index(count_b,1)).fftype])), strtrim(char([atom(Bond_index(count_b,2)).fftype]))};
        fprintf(fid, '%-5i %-5i %-5i %s %-8.4f %s-%s \n', Bond_order{count_b,:});
        count_b = count_b + 1;
    end
end

try
    if numel(Bond_order)>0
        assignin('caller','Bond_order',Bond_order);
        disp('These atom types has bonds')
        unique(Bond_order(:,end-1:end))
    end
catch
    disp('Found no bonds')
end

if n_default_bonds > 0
    fprintf('%i bonds have no minff bondtype and were written without parameters,\n',n_default_bonds);
    disp('so Gromacs will take b0 and kb from the [ bondtypes ] section of min.ff')
end

fprintf(fid, '\n');
fprintf(fid, '\n');
fprintf(fid, '[ angles ] \n');
fprintf(fid, '%s\n','; i    j   k   type   theta   force.c.');

count_a = 1;%explicit_angles = 0;
angletype=1; Angle_order={};
%Angle_index=sortrows(Angle_index);
while count_a <= length(Angle_index) %nAngles;
    if explicit_angles == 1
        if sum(ismember(Angle_index(count_a,1:3),ind_H))==1
            % M-O-H angles. The published form is E=k*(theta-theta0)^2 with
            % k=6 kcal/mol/rad^2 for Mg and 15 for Al, Si, Fe and Ca, whereas
            % Gromacs uses V=1/2*k*(theta-theta0)^2, so k is given below as
            % k*4.184*2, i.e. 50.208 and 125.52 kJ/mol/rad^2. theta0=110 throughout.
            % Mg: Pouvreau, Greathouse, Cygan and Kalinichev 2017.
            % Al, Si, Fe and Ca: the same authors, 2017 and 2019.
            if sum(ismember(Angle_index(count_a,1:3),ind_Mgo))>0 % Mgo and Mgh, see ind_Mgo
                adeg=110;
                ktheta=50.208; % 6 kcal/mol/rad^2
            elseif sum(ismember(Angle_index(count_a,1:3),ind_Al))>0
                adeg=110;
                ktheta=125.52; % 15 kcal/mol/rad^2
            else
                adeg=110;
                ktheta=125.52; % 15 kcal/mol/rad^2, earlier 251.04 and 96.232*10
            end

        elseif sum(ismember(Angle_index(count_a,1:3),ind_H))==2  %             && sum(ismember(Angle_index(count_a,1:3),ind_Oh))>0 && sum(ismember(Angle_index(count_a,1:3),ind_Oct))>0
            adeg=109.47; % SPC water
            ktheta=383; % SPC water
            % elseif sum(ismember(Angle_index(count_a,1:3),ind_Al))==1 && sum(ismember(Angle_index(count_a,1:3),ind_Si))==1
            %     adeg=130; % Perfect octahedra
            %     ktheta=2000.00; % 1422.56;
            % elseif sum(ismember(Angle_index(count_a,1:3),ind_Al))>0
            %     adeg=90; % Perfect octahedra
            %     ktheta=2000.00; % 1422.56;
            % elseif sum(ismember(Angle_index(count_a,1:3),ind_Si))==1
            %     adeg=109.47; % Perfect tetrahedra
            %     ktheta=2000.00; % 1422.56;
        else % Orig Interface 2005
            adeg=Angle_index(count_a,4);
            ktheta=KANGLE;
        end
        Angle_order(count_a,:)= {Angle_index(count_a,1), Angle_index(count_a,2), Angle_index(count_a,3), angletype, round2dec(adeg,2),	ktheta, ';', strtrim(char([atom(Angle_index(count_a,1)).type])), strtrim(char([atom(Angle_index(count_a,2)).type])), strtrim(char([atom(Angle_index(count_a,3)).type]))};
        fprintf(fid, '%-5i %-5i %-5i %-5i %-6.2f   %-8.2f %s %s-%s-%s\n', Angle_order{count_a,:});
        count_a = count_a + 1;
    else
        Angle_order(count_a,:)= {Angle_index(count_a,1), Angle_index(count_a,2), Angle_index(count_a,3), angletype, ';', round2dec(Angle_index(count_a,4),2), strtrim(char([atom(Angle_index(count_a,1)).fftype])), strtrim(char([atom(Angle_index(count_a,2)).fftype])), strtrim(char([atom(Angle_index(count_a,3)).fftype]))};
        fprintf(fid, '%-5i %-5i %-5i %-5i %s %-6.2f %s-%s-%s\n', Angle_order{count_a,:});
        count_a = count_a + 1;
    end
end
fprintf(fid, '\n');
fprintf(fid, '\n');

if numel(Angle_order)>0
    assignin('caller','Angle_order',Angle_order);
    disp('Found angles between..')
    unique(Angle_order(:,end-2:end))
end

if exist('Total_charge','var')
    disp('Total charge for the .itp file was')
    round2dec(Total_charge,6)
end

% Defining [ exclusions ]
%     if length(Angle_index) > 0;
%
%         fprintf(fid, '\n');
%         fprintf(fid, '\n');
%         fprintf(fid, '[ exclusions ] \n');
%         fprintf(fid, '%s\n','; i    j   k   type');
%
%         count_excl = 1;
%         Excl_index=[Angle_index(:,1) Angle_index(:,2) Angle_index(:,3); Angle_index(:,2) Angle_index(:,3) Angle_index(:,1); Angle_index(:,2) Angle_index(:,3) Angle_index(:,1)];
%         while count_excl <= length(Excl_index);
%             Excl_order(count_excl,:)= {Excl_index(count_excl,1), Excl_index(count_excl,2), Excl_index(count_excl,3),';', strtrim(char(XYZ_labels(Excl_index(count_excl,1)))), strtrim(char(XYZ_labels(Excl_index(count_excl,2)))), strtrim(char(XYZ_labels(Excl_index(count_excl,3))))};
%             fprintf(fid, '%-5i %-5i %-5i %s %s-%s-%s\n', Excl_order{count_excl,:});
%             count_excl = count_excl + 1;
%         end
%
%     end

%%%%%%%%%%%%%%%%%%

fprintf(fid, '#ifdef POSRES_XY_MMT_1  \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');

for i = 1:nAtoms
    if ismember(i,ind_Oct)
        pos_res(i,:) = {num2str(i), '1', '100', '100', '10000'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES_XY_MMT_2  \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    if ismember(i,ind_Oct)
        pos_res(i,:) = {num2str(i), '1', '1000', '1000', '0'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

%%%%%%%%%%%%

if strncmpi(ffname,'minff',5)
    fprintf(fid, '#ifdef POSRES_MINFF \n');
    fprintf(fid, '[ position_restraints ] \n');
    fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
    for i = 1:nAtoms
        pos_res(i,:) = {num2str(i), '1', '1000', '1000', '1000'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
    end
    fprintf(fid, '#endif \n');
end

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    pos_res(i,:) = {num2str(i), '1', '1000', '1000', '1000'};
    fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES_noH \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    if strncmpi([atom(i).type],'H',1)==0
        pos_res(i,:) = {num2str(i), '1', '1000', '1000', '1000'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES_XYZ \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    if strncmpi([atom(i).type],'H',1)==0
        pos_res(i,:) = {num2str(i), '1', '500', '500', '500'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES_XY \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    if strncmpi([atom(i).type],'H',1)==0
        %         if strcmp([atom(i).type],'Al') > 0 || strcmp([atom(i).type],'Mgo') > 0
        pos_res(i,:) = {num2str(i), '1', '1000', '1000','0'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
        %         end
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES_Oct_500 \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    if ismember(i,ind_Al)
        pos_res(i,:) = {num2str(i), '1', '500', '500', '500'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
        % fprintf(fid, '\n');
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');

fprintf(fid, '#ifdef POSRES_Y_100 \n');
fprintf(fid, '[ position_restraints ] \n');
fprintf(fid, '%s\n','; atom  type      fx      fy      fz');
for i = 1:nAtoms
    if ismember(i,ind_Oct)
        pos_res(i,:) = {num2str(i), '1', '1000', '100', '1000'};
        fprintf(fid, '%6s\t%6s\t%6s\t%6s\t%6s\n', pos_res{i,:});
        % fprintf(fid, '\n');
    end
end
fprintf(fid, '#endif \n');

fprintf(fid, '\n');
fprintf(fid, '\n');


fclose(fid);

[atom(strcmp([atom.type],{'Ow'})).type]=deal({'OW'});
[atom(strcmp([atom.type],{'Hw'})).type]=deal({'HW'});

atom_itp=atom;
assignin('caller','atom_itp',atom_itp);
assignin('caller','Bond_index',Bond_index);
assignin('caller','Angle_index',Angle_index);
assignin('caller','nBonds',nBonds);
assignin('caller','nAngles',nAngles);
% assignin('caller','atom',atom);
% atom = charge_atom(atom,Box_dim,ffname,watermodel,'more');
% assignin('caller','Total_charge',Total_charge);
% assignin('caller','Masses',Masses);

% toc
