This is a messy repo for discoveries I have personally walked an LLM through making regarding perfect seamless mondrian partitions and their building blocks. I am not a professional math person, I just found this interesting and possibly useful. I'll try to leave enough breadcrumbs for forensics but I'll probably skip the academic style citation honors etc.

The work here is not properly curated and files may wind up disappearing if they seem irrelevant, should be able to just pull from the git history if you need to.

I make no guarantee against the discoveries not being already known by the time I found them, it being a hot new topic an all.

The original discoveries were k24 and k42 (rectangle count). However I wanted power of 2 because it seemed like an obvious lookup table generator to my uneducated eyes. So after many failed narrowed down brute force attempts (probably just a failure to use GPU imaginatively) I got Gemini Neon to come up with a strategy based on the smallest-N 42 rectangle and smallest-N 24 rectangle one, using a sort of zipper pinwheel thing.

64 was hard to discover, but 128 was not. 256 is also found. The versions we have are bootstrapped from the k65 one. There was a recipe using a pool of rectangles.

The structures are sets of equal-area, unique rectangles that pack exactly into a fault-free square shape.

The numeric identifiers are mostly LLM inventions so don't overthink them but k means number of unique rectangles so it can work as a general classifier.

Since the numbers are very big by current memory standards, we will probably be using them as abstractions like torroidal graphs. Each rectangle gives each address a pair of neighbors from which memory squares can be built.

Prior work used:
- [k=24 minimal](https://github.com/platers/mondrian-problem)
- [k=42 minimal](https://github.com/skyho0526/perfect-mondrian-partition/blob/main/README.md)
