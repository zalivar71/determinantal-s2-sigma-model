# Explore S² with an AI reader

[Home](../README.md) · [Physics map](map.md) · [Verification](verify.md)

First check whether the assistant can actually open the files. If it cannot, supply the relevant files from a local copy. Ask it to cite a section and distinguish a calculation it ran from a number it read. Choose **one** of the following tasks.

## Explain a result

Give the reader [the introduction](README.md), [the experiment](experiments.md) and [the ring record](../v5/PASSPORT.md).

> Explain how the arrows can stay at the same locations while a wave travels. Then use the control run to show why the work in a moving window and the mean radius can change differently. Show one calculation. What would we still need to measure before calling the ring stable?

## Investigate a physical question

Use [the fifth edition](../v5/README.md), [the question index](../v5/QUESTIONS.md) and [the joint tests](../v5/JOINT.md).

> Choose the question I specify. Identify the action, background and data in the proposed answer. Find the strongest result and the first missing step. Separate exact results, numerical observations, hypotheses and open questions. Flag any change of assumptions between steps and link each claim to the files you read.

## Reconstruct independently

For this task use a fresh session with **only the contents of** `v5/BLIND/`. Do not send the whole repository, this guide or expected physical identities. Use the prompt below on its own.

> Start at base/CORE.md and DEPENDENCIES.md. Pick a step from paths.json, state its inputs and reconstruct its dependencies in order. Separate proof from measurement. Report the first implication you cannot justify and what would settle it. Where code is provided, list exactly what you executed and what remains unchecked.

If the reader already saw an interpretation, label the work an informed reconstruction. For a direct challenge to the authors, follow [the referee guide](../AGENTS.md) and [report the first discrepancy](../CONTRIBUTING.md).
