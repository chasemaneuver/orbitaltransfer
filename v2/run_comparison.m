function [cases,sweep,sweepDV,L] = run_comparison(outdir,n)
% RUN_COMPARISON   Recalculate and validate the paper's state-to-state designs.
%   [cases,sweep,sweepDV] = run_comparison() runs the reference grid in memory.
%   run_comparison('new_results') also writes CSV files and a MAT workspace.
%   The optional second argument is the grid size (default 960).
%   An existing path is never overwritten. Run from the v2 directory.
if nargin < 1, outdir = ''; end
if nargin < 2, n = 960; end
outdir = char(outdir);
if ~isempty(outdir)
    assert(~isfolder(outdir) && ~isfile(outdir),'Choose a new results directory.')
end
[L,C] = optimize_lambert(n,false);
[cases,sweep,sweepDV] = assemble_cases(L);
% These values are regression checks, never inputs to trajectory calculations.
J = [8.4911671484 6.7934765039 16.9858682428 18.6863132338 ...
     7.4878254894 7.2015463677 7.2328161779];
T = [22814.261923 61455.378203 repmat(14159.470384,1,5)];
assert(max(abs([cases.J]-J))<1e-7,'Check costs and grid resolution.')
assert(max(abs(arrayfun(@(x) x.t(end),cases)-T))<1e-5)
assert(isequal([cases(3:6).wait]>1e-6,[false false true false]))
assert(cases(5).meet==L.P.T && cases(6).meet<L.P.T)
assert(cases(5).J<L.ref.J && cases(6).J<cases(5).J)
assert(all(abs(sum(sweepDV,2)-sweep(:,2))<1e-10))
assert(all(diff(sweep(:,3))>0))
fprintf('MATLAB %s, grid %d\n',version,n)
fprintf('%-20s %12s %14s %14s %13s %13s\n','Design','J (km/s)','Meeting (s)','Finish (s)','dr (km)','dv (km/s)')
for x=cases
    fprintf('%-20s %12.8f %14.6f %14.6f %13.4g %13.4g\n',x.name,x.J,x.meet,x.t(end),x.dr,x.dvErr)
end
if isempty(outdir), return, end
mkdir(outdir)
save(fullfile(outdir,'results.mat'),'cases','sweep','sweepDV','L','C','n')
summary = cell(numel(cases),12);
events = cell(0,20);
for i=1:numel(cases)
    x = cases(i);
    summary(i,:) = {x.name,x.J,x.wait,x.flight,x.meet,x.coast,x.t(end), ...
        x.rmin,x.rdR,x.rdV,x.dr,x.dvErr};
    for k=1:numel(x.t)
        events(end+1,:) = [{x.name,k,x.t(k)},num2cell([x.r(k,:) x.vminus(k,:) x.vplus(k,:) ...
            x.dv(k) x.oeMinus(k,:) norm(x.r(k,:))])]; %#ok<AGROW>
    end
end
writecell([{'case','J_km_s','wait_s','Lambert_s','meeting_s','final_coast_s', ...
    'finish_s','rmin_design_arc_km','meeting_dr_km','meeting_dv_km_s', ...
    'final_dr_km','final_dv_km_s'};summary],fullfile(outdir,'comparison.csv'))
writecell([{'case','event','t_s','rx','ry','rz','vx_before','vy_before','vz_before', ...
    'vx_after','vy_after','vz_after','impulse_km_s','a_before','e_before','i_before', ...
    'raan_before','omega_before','nu_before','radius_km'};events],fullfile(outdir,'events.csv'))
s = array2table([sweep sweepDV],'VariableNames',{'ra_km','J_km_s','finish_s', ...
    'circularize','inject','plane','tangential','insert','apsides'});
writetable(s,fullfile(outdir,'sweep.csv'))
end
