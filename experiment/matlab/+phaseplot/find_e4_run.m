function runDir = find_e4_run(groupDir)
% Look for a completed local or returned BSCC trajectory in E4.
runDir = "";
for name = ["3d_nss","E4_3d_NSS_results"]
    candidate = fullfile(groupDir,name);
    report = fullfile(candidate,'results.txt');
    if isfile(report) && ~isempty(regexp(fileread(report),'(?m)^status=complete\r?$','once'))
        runDir = candidate;
        return;
    end
end
end
