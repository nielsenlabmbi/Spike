function copyProjectFiles(project,includeOnly,localPath)

%copy project files from local machine to z
%assumption is that local files are organized using a similar organization
%(animal\animal_u_e\files) to z
%will only copy if local files are missing from z or are newer than files
%on z

arguments
    project (1,1) string {mustBeText}
    includeOnly (1,1) double {mustBeMember(includeOnly, [0 1])}
    localPath (1,1) string {mustBeText}
end

%call getProjectFiles to get base information
projList=getProjectFiles(project,includeOnly);
projList=convertvars(projList,'probeId',@num2str);


%depending on the data type, copy different files
fileSU={'threshold';'extractSpk';'extractSpkProp';'spkSort'};
fileMU={'MUthreshold';'MUextractSpk';'MUextractSpkProp';'MUspkMerge'};

ZPath='Z:\EphysNew\processedSpikes';

for i=1:height(projList)
    switch projList.datatype{i}
        case 'SU'
            AUE=[projList.experimentId{i} '_u' projList.unitNr{i} '_' projList.experimentNr{i}];
            localBase=fullfile(localPath,projList.experimentId{i},AUE,[AUE '_p' projList.probeId(i)]);
            dstBase=fullfile(ZPath,projList.experimentId{i},AUE,[AUE '_p' projList.probeId(i)]);

            for f=1:length(fileSU)
                localFile=[localBase '_' fileSU{f} '_' projList.sortSuffix{i} '.mat'];
                dstFile=[dstBase '_' fileSU{f} '_' projList.sortSuffix{i} '.mat'];
                copyIfNewer(localFile, dstFile);
            end
        case 'MU'

        otherwise
            disp(['Unknown datatype: ' projList.datatype{i}])
    end


end


function copied = copyIfNewer(src, dst)
%COPYIFNEWER Copy src to dst only if src is newer (or dst doesn't exist).
    s = dir(src);
    if isempty(s)
        error('Source not found: %s', src);
    end

    d = dir(dst);
    tol = 2/86400;   % 2-second tolerance (FAT/network drives round timestamps)

    if isempty(d) || s.datenum > d.datenum + tol
        copyfile(src, dst);
        copied = true;
        disp(['Copied: ' src]);
    else
        copied = false;
        disp(['Skipped (Z is newer): ' src]);
    end
end