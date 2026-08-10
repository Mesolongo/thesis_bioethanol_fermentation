Subject: A few things I'd like your input on before I lock in the fermentation results

Hi Dr. Nihal,

I've got the kinetic model for all three fermentation modes (batch, fed-batch, continuous) working now, RSM/CCD optimization included, and I caught and fixed a bug where ethanol production wasn't being capped properly in one of the two production terms. Before I write these up as final results though, there are a few judgment calls I made along the way that I'd rather run by you than just assume are fine. I've attached the full assumptions log (PDF) if you want to see the actual numbers behind any of this.

The biggest one: I'm using Pmax = 73.55 g/L (peak ethanol concentration) from one specific study, but the wider literature range for this strain is more like 90-100 g/L, and there's a newer paper (Silva et al. 2024) that treats this ceiling as something that depends on temperature and starting substrate rather than a fixed number. If I switched to that, it would probably turn batch mode's result into an actual temperature optimum instead of the flat line it is now. That's a real structural change to the model though, not just swapping a number, so I didn't want to touch it without checking with you first.

Speaking of batch mode - the result there turned out to be a bit odd. Once I actually dug into it, temperature and pH don't matter at all above a certain starting substrate concentration (around 153 g/L), the model just hits the ethanol ceiling regardless. So there's no real "optimal temperature" for batch mode the way there is for fed-batch and continuous, it's really an S0 threshold. One thing I could try: measuring how fast each temperature reaches the ceiling instead of how much ethanol there is at a fixed time - that would probably show a real optimum even though the endpoint is tied. Want me to run that before we talk, or is the S0-threshold framing enough on its own?

Also - alpha, beta, and ms (the Luedeking-Piret and maintenance constants) still don't have real literature values, I set them to reasonable placeholder numbers just to get the model running. Ideally these would come from fitting actual batch time-course data. Do you have anything like that I could use, or should I just keep them as stated assumptions for now?

A couple smaller ones: for fed-batch I assumed a constant feed rate rather than the more realistic increasing-feed strategy - is that an okay simplification for the scope of this? And for continuous mode, one of the CCD design points actually washes out (goes to zero) - should I report that as part of the result or just narrow my dilution rate range so it doesn't happen?

Let me know if it's easier to just talk through this in person - happy to bring my laptop and walk through the notebooks directly if that's faster than back-and-forth over email.

Thanks,
Meschac
