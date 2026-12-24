# Claude's unproven ideas: do NOT give this file to the research agents
Claude's opinions, from memory, not from papers. To be tested against the reports afterwards.
- GSIS needs a kinetic solver under it and changes the speed, not the converged answer.
- Its corrections vanish in the bulk but not within a few mean free paths of a wall.
- Open links: collision model (BGK, Shakhov, ES-BGK, rotation of D2), form of the characteristics method (exchange between
  cells or fixed directions and speeds), acceleration (GSIS, Anderson, diffusion synthetic).
- Possible challengers: fluid with slip or extra moments, precomputed response of the sub-divertor. A bridging formula
  gives EIRENE too little.
- Suggestion, not decided: match EIRENE's BGK first, with the collision model easy to swap.
- BGK matched to viscosity: likely good enough when walls and incoming gas have about the same temperature; doubtful with
  hot gas from the divertor or a cold pump.
