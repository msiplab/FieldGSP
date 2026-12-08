function plan = buildfile
%BUILDFILE Tasks for buildtool: test (runs the unit tests in tests/)
%   Usage: from the repository root,  buildtool test
plan = buildplan(localfunctions);
plan("test") = matlab.buildtool.tasks.TestTask("tests",SourceFiles="code",Strict=false);
plan.DefaultTasks = "test";
end
