# M0 six-viewport interaction attempt — status

This run did **not** complete and is not acceptance evidence. It started at 1920×1080 and recorded i01–i24; i30 Pointer Lock failed because the test's lock-acquisition gesture was not followed by a successful center-pick in this long combined session. i25 timed out, cascading into failures of i26–i28 after the server was interrupted. The managed run was stopped to avoid continuing the cascading hang.

The prior isolated i25 test (`isolated-touch-and-mouse-pan-che-cdabcbed`) exited 0: touch_pan=True and mouse_pan=True (1/1). An isolated i30 retest exited 0: normal and Pointer Lock both selected `fof_halo:0`, with camera yaw/pitch unchanged. Details: `m0-i30-pointerlock-camera-debug/1920x1080/transcript.json`.

Do not count this suite. Root issues to address before rerun: isolate i30 in the long suite or reset cleanly before lock acquisition, and diagnose why i25's touch gesture hangs only in the combined check sequence. No evidence for the other five viewports was produced by this attempt.
