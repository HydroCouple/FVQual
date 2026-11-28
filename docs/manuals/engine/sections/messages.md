@page fvq_messages Diagnostic messages and recovery

The CLI writes a diagnostic to the terminal and returns a failure status for a rejected run. The C ABI exposes the same types of errors through a status code and thread-local detail. Capture the failing argument, path, stage of the model lifecycle and first diagnostic before changing the case.

| Observed condition | Likely cause | Recovery |
|---|---|---|
| Package import requests CRS, datum or elevation kind | Source geometry lacks explicit semantics | Supply a projected CRS or intentional LOCAL system, the vertical datum, and `bed-elevation` or `terrain-elevation`. Inspect the produced package |
| Projected CRS validation requires GDAL | SDK lacks the projected-coordinate validation backend | Use a GDAL-enabled SDK for the projected dataset |
| A dry column prevents initialization | Initial water level is at or below a bed, or the depth is in the wrong datum | Check water elevations and connected wet domain. The depth-averaged dry-front benchmark does not qualify drying in the layered solver |
| Initial state has an incompatible shape | A face field, layered field and scalar have been interchanged | Read the mesh counts and use the argument shapes in @ref fvq_inputs |
| Boundary pair is not an exterior edge, or assigned twice | A pair identifies an internal edge, wrong node numbering, or overlapping boundaries | Compare connectivity against the imported face order and assign each exterior edge once |
| Scheduled input fails at initialization | First timestamp is nonzero, later timestamps repeat, or a scheduled species is missing | Restore strictly increasing elapsed seconds and use the same scheduled columns in each record |
| A live interval or species mapping is refused | Epoch, frame identity, mesh order, ownership or mass basis differs | Compare both ends of the exchange before retrying. Replay identical frames with their original IDs |
| Budget closes but predicted field is implausible | Correct global input placed in the wrong cell, excessive diffusion, incorrect initial stratification or forcing | Compare depth-resolved values, residence time, wind orientation and energy terms against independent data |

The C ABI defines `FVQ_OK` and the error families `FVQ_ERR_NULL_ARGUMENT`, `FVQ_ERR_INVALID_ARGUMENT`, `FVQ_ERR_MESH`, `FVQ_ERR_SIGMA`, `FVQ_ERR_LIFECYCLE`, `FVQ_ERR_DRY_COLUMN`, `FVQ_ERR_SPECIES`, `FVQ_ERR_FILE`, `FVQ_ERR_UNSUPPORTED`, `FVQ_ERR_ALLOCATION` and `FVQ_ERR_INTERNAL`. Read `fvq_last_error()` on the same thread immediately after failure and copy the text if it must survive subsequent calls. For a reproducible failure retain the original mesh, deck, composition and engine revision. [Error definitions](../../../../include/fvqual/capi/fvqual_engine.h)
