function draw_study(location,groups,detail)
if nargin<1 || strlength(string(location))==0,location=fullfile(pwd,'Figures');end
if nargin<2,groups=["basic","registration","decisions","model","intervention","accuracy","checks","selection","windows","threshold","intervals","composition","returns","contact"];end
if nargin<3,detail='';end
folder=fileparts(mfilename('fullpath'));study=fileparts(fileparts(folder));
data=fullfile(study,'Derived');inputs=fullfile(study,'Inputs');
if ~isfolder(location),mkdir(location);end
dest=tempname;mkdir(dest);
tidy=onCleanup(@()rmdir(dest,'s'));
set(groot,'defaultFigureVisible','off');
if any(string(groups)=="basic")
    plot_domain(fullfile(data,'loading'),dest)
    base=fullfile(data,'intervention');x=fullfile(inputs,'intervention');
    plot_probe(base,x,dest)
    plot_pair(base,x,dest)
end
if any(string(groups)=="registration")
    draw_section_figures(fullfile(data,'screen'),dest)
    draw_screening_figures(fullfile(data,'screen'),dest)
end
if any(string(groups)=="decisions")
    draw_observation_counts(fullfile(data,'screen'),dest)
    draw_target_selection(fullfile(data,'screen'),dest)
    draw_measurement_witness(fullfile(data,'readings'),dest)
end
if any(ismember(string(groups),["model","intervention","accuracy","checks","selection","windows","threshold","intervals","composition","returns","contact"]))
    draw_evidence(data,inputs,dest,groups)
end
style_quantitative(dest,location,strings(0),detail)
end
