#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent21()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-69188.56,225.6143,392075.2);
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
   
   Double_t g_avg_et2_cent21_fx1142[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent21_fy1142[8] = { 156.8011, 1178.957, 14142.88, 65623.66, 174761.4, 335465.4, 517272.2, 303107.1 };
   Double_t g_avg_et2_cent21_fex1142[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent21_fey1142[8] = { 0.2570721, 2.373188, 32.40972, 160.9624, 443.3403, 869.9153, 1357.298, 803.6483 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent21_fx1142,g_avg_et2_cent21_fy1142,g_avg_et2_cent21_fex1142,g_avg_et2_cent21_fey1142);
   gre->SetName("g_avg_et2_cent21");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent211142 = new TH1F("Graph_g_avg_et2_cent211142","Graph",100,0,185.8);
   Graph_g_avg_et2_cent211142->SetMinimum(1);
   Graph_g_avg_et2_cent211142->SetMaximum(369012);
   Graph_g_avg_et2_cent211142->SetDirectory(nullptr);
   Graph_g_avg_et2_cent211142->SetStats(0);
   Graph_g_avg_et2_cent211142->SetLineWidth(2);
   Graph_g_avg_et2_cent211142->SetMarkerStyle(20);
   Graph_g_avg_et2_cent211142->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent211142->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent211142->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent211142->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent211142->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent211142->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent211142->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent211142->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent211142->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent211142->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent211142->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent211142->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent211142->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent211142->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent211142->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent211142->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent211142->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent211142->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent211142->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent211142->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent211142);
   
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
      tex = new TLatex(0.19,0.75,"42-44%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
