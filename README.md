# GRBL-Post
A post processor for CAMWorks / SolidWorks CAM for FluidNC (http://wiki.fluidnc.com/), a GRBL-compatible CNC firmware (https://github.com/grbl/grbl)

This is developed using Universal Post Generator (UPG-2) utility available from 
https://camworks.com/universal-post-generator/

It is intended to be used with FluidNC CNC routers. The output is plain GRBL-style G-code (no canned cycles, cutter compensation, G52 or subprograms), so with little or no modification it should also work with other GRBL controllers.

Specifically I'm using it on a RS-CNC32 (https://www.makerfr.com/en/cnc/rs-cnc32/), similar to a Carbide 3D Shapeoko or OPENBUILDS WORKBEE.

To use, direct SolidWorks CAM or CAMWorks to the post processor in the Machine - Post Processor setup of the CAMWorks NC Manager.

To edit, open in UPG-2 and/or EC Edit-2 (on Windows)

To compile, open in UPG-2 and hit compile. The .ctl file will be deposited in the C:\CAMWorksData\UPG-2\ctl\ folder.

To test, I connect to my controller using UGS (https://winder.github.io/ugs_website/) or the FluidNC WebUI. While I don't use this method for normal operation, it's good to run test files to see the controller's response. 

Output notes:
- No machine coordinates (G53) are used, so the machine does not need to be homed. All moves are in the work coordinate system (G54, Z0 = top of stock).
- Program starts with `G0 G54 G17 G21 G40 G90 G94` (metric).
- Tool change is manual: `G0 Z25.` (safe Z), `M5`, `(MSG Change to T<n>)`, `M0` pause. Change the tool, re-zero Z, then cycle start (`~`) to continue; the spindle restarts with a 3 s spin-up dwell.
- Drilling is output as long-hand G0/G1 moves (canned cycles disabled).
- Program ends with `G0 Z25.`, `M5`, `M30`.
- Machine-readable comments for G-code viewers/simulators (e.g. TouchNC), in the CAM-neutral format of [TouchNC's gcode-comments.md](https://github.com/dumitru-petrusca/TouchNC/blob/main/docs/gcode-comments.md): `(STOCK L=<length> W=<width> H=<height>)` at the top of the file, and after each tool comment one line `(TOOL T<n> TYPE=<type> D=<diameter> CR=<corner radius> FL=<flute length> SD=<shank diameter> [ANGLE=<point angle>|TAPER=<taper>])`. `TYPE` is the standard name of the CAMWorks tool type (FLAT, BALL, BULL, DRILL, WOODRUFF, ...; codes in `docs/tool_types.txt`). Stock values need a stock and Fixture Coordinate System in CAMWorks, otherwise they are 0.
- Z25 must be reachable above your Z0: without homing there are no soft limits.

This is work in progress and might not work as you intend. Please test before walking away from your machine. 

Useful Post information:
https://wiki.shapeoko.com/index.php/G-Code#Post_Processors

This project has drawn inspiration from:
http://www.restrictedayerspace.net/cnc/grbl-postprocessor-for-solidworks/
https://github.com/gnea/grbl/issues/237
https://hawkridgesys.com/products/cam/post-processors/carbide-3d-shapeoko

However, none of these posts did what I needed or outputted gcode that my grbl controller could work with.
