This is for taking credit online for discoveries I have personally walked an LLM through making.

It is not properly curated. I make no guarantee against it being already known by the time I came up with it.

I wanted power of 2 because it seemed like an obvious lookup table generator to my uneducated eyes. So after many failed narrowed down brute force attempts (probably just a failure to use GPU imaginatively) I got Gemini Neon to come up with a strategy based on the smallest 42 rectangle and the smallest 24 rectangle one, using a sort of zipper pinwheel thing.

64 was hard to discover for some reason, but 128 was not. There was a recipe using a pool of rectangles.
The numeric identifiers are mostly LLM inventions so don't overthink them but k means number of unique rectangles so it can work as a general classifier.

Prior work used:
- [k=24 minimal](https://github.com/platers/mondrian-problem)
- [k=42 minimal](https://github.com/skyho0526/perfect-mondrian-partition/blob/main/README.md)
