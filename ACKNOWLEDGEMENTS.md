# Acknowledgements

## Project history and agentic coding
*In an attempt to shed light on the history of the package and how agentic coding was employed.*

The diagramatic history of the project:
`qespace_cft <- qespace_cef <- crysfipy (MS) <- crysfipy (Czechia)`

I (MS) wanted to learn about CEF calculations around 2020, when I did not hear about pyCrystalField, and only knew McPhase.
As a big fan of python I searched PYPI and found `crysfipy` implemented by Czech scientists and friends: Petr Cermak and his team.
I forked the project and adapted to my use case, with major development of setting up calculation of neutron scattering intensity for single-crystal,
that is, expanding on the idea of powder average. I used it for two publications (CePdAl3 and ErFeO3) as `crysfipy-v1.2`.
Later, I realized that this project would be a great piece in my broader suite of python software `qespace`.

With help of Claude Code I polished `crysfipy`, continued the versioning, but renamed it to `qespace_cef` and released it as `v1.3`.
Claude let me know of some critical bugs: wrong units in thermodynamic functions, errors in calculating magnetic susceptibility.
This was unexpected, as I have thested those against reported values, albeit not very critaically, as I didn't publish those values.
I started to fix the bugs with Claude's extensive help, while reviewing every line of code myself.

During that process I realized that reviewing every line of code is not efficient. I could design extensive tests, based on physics (angular momentum operator algebra, and formulas) and other packages (crysfipy, sunny) which will do much better work than my review.
I could design system architecture and physical conventions driving the development of the package, which is how `decision` folder was created.
This allowed me to think more about physics and meaning of objects and functions rather than implementation.

This made a large conceptual jump for me on the method of working. I still read every file, with bit less care about unit testing, but still glance over them.
I convinced myself the big tests with other software, and with analytical formulas is the real deal, while unit tests are more for debugging.

The effort decsribed in last two paragraphs resulted in `v2` and once again renaming of the package to `qespace_cft`.
I think about names and purpose a lot, so renaming happens often with me.


