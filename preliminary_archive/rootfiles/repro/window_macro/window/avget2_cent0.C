#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent0()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1908051,225.6143,1.08123e+07);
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
   
   Double_t g_avg_et2_cent0_fx1121[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent0_fy1121[8] = { 1837.835, 21867.38, 330665, 1701998, 4721296, 9251162, 1.442214e+07, 8492557 };
   Double_t g_avg_et2_cent0_fex1121[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent0_fey1121[8] = { 2.105684, 27.57217, 434.0927, 2286.819, 6460.723, 12907.16, 20422.58, 12213.91 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent0_fx1121,g_avg_et2_cent0_fy1121,g_avg_et2_cent0_fex1121,g_avg_et2_cent0_fey1121);
   gre->SetName("g_avg_et2_cent0");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent01121 = new TH1F("Graph_g_avg_et2_cent01121","Graph",100,0,185.8);
   Graph_g_avg_et2_cent01121->SetMinimum(1);
   Graph_g_avg_et2_cent01121->SetMaximum(1.017628e+07);
   Graph_g_avg_et2_cent01121->SetDirectory(nullptr);
   Graph_g_avg_et2_cent01121->SetStats(0);
   Graph_g_avg_et2_cent01121->SetLineWidth(2);
   Graph_g_avg_et2_cent01121->SetMarkerStyle(20);
   Graph_g_avg_et2_cent01121->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent01121->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent01121->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent01121->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent01121->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent01121->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent01121->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent01121->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent01121->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent01121->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent01121->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent01121->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent01121->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent01121->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent01121->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent01121->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent01121->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent01121->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent01121->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent01121->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent01121);
   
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
      tex = new TLatex(0.19,0.75,"0-2%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
