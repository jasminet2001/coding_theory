The problem that coding theory tries to solve is the following: Suppose that we want to transmit
a message w across an unreliable channel. This means that this channel can introduce errors into
our message and the intended recipient will receive instead a corrupted message w
′
. How does this
recipient recover the original message w?
Coding theory mathematically models the following idea: add additional information to the message
w so that, even if errors are introduced during the transmission, the original message w can be re￾covered. The process of adding this additional information to w is called encoding while the process
of recovering w from the (potentially faulty) transmission of the encoding of w is called decoding.
Procedures for encoding and decoding together form a code.
