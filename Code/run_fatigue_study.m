function run_fatigue_study(component)
if nargin==0,component="decisions";end
base=fileparts(mfilename('fullpath'));
addpath(fullfile(base,'competition'),fullfile(base,'intervention'),fullfile(base,'loading'));
addpath(fullfile(base,'analysis','mechanism'),fullfile(base,'analysis','target_selection'));
switch string(component)
 case "fields"
    damage_probe;damage_stream;validate_probe;validate_pair;validate_restoration;run_domain;
 case "decisions"
    run_competition('module');run_competition('analysis');run_mechanism;target_selection;reading_locations;
 case "readings"
    reading_locations;
 case "figures"
    run_competition('figures');
 otherwise
    error('Select fields, decisions, readings or figures')
end
end
