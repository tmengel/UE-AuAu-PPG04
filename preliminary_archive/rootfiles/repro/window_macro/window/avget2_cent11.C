#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent11()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-381626.3,225.6143,2162555);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent11_fx1132[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent11_fy1132[8] = { 503.1271, 4965.317, 69486.38, 346523.8, 949796.2, 1850315, 2876796, 1692489 };
   Double_t g_avg_et2_cent11_fex1132[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent11_fey1132[8] = { 0.6708222, 7.6904, 115.3252, 595.1946, 1663.726, 3293.854, 5174.351, 3077.92 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent11_fx1132,g_avg_et2_cent11_fy1132,g_avg_et2_cent11_fex1132,g_avg_et2_cent11_fey1132);
   gre->SetName("g_avg_et2_cent11");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent111132 = new TH1F("Graph_g_avg_et2_cent111132","Graph",100,0,185.8);
   Graph_g_avg_et2_cent111132->SetMinimum(1);
   Graph_g_avg_et2_cent111132->SetMaximum(2035346);
   Graph_g_avg_et2_cent111132->SetDirectory(nullptr);
   Graph_g_avg_et2_cent111132->SetStats(0);
   Graph_g_avg_et2_cent111132->SetLineWidth(2);
   Graph_g_avg_et2_cent111132->SetMarkerStyle(20);
   Graph_g_avg_et2_cent111132->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent111132->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent111132->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent111132->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent111132->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent111132->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent111132->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent111132->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent111132->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent111132->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent111132->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent111132->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent111132->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent111132->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent111132->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent111132->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent111132->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent111132->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent111132->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent111132->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent111132);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"22-24%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
