- **Cavitation nuclei as parcels, and the hybrid with the vapour (step 36, CV7).**
  `[nuclei]` carries the gas nuclei of a liquid through a transient flow.
  Each follows the equation of Keller and Miksis, so small nuclei pass a low
  pressure that lets large ones cavitate (Blake's threshold). With
  `[nuclei.hybrid]` a bubble that outgrows a tenth of its cell becomes vapour
  of the two-fluid model, and vapour that shrinks comes back as a parcel.
