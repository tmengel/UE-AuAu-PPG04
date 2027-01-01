#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent3()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1299101,225.6143,7361578);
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
   
   Double_t g_avg_et2_cent3_fx1124[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent3_fy1124[8] = { 1327.884, 15217.66, 226937.5, 1161849, 3216998, 6298676, 9816932, 5780406 };
   Double_t g_avg_et2_cent3_fex1124[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent3_fey1124[8] = { 1.466586, 18.75579, 292.3819, 1531.56, 4302.764, 8530.889, 13407.29, 7964.685 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent3_fx1124,g_avg_et2_cent3_fy1124,g_avg_et2_cent3_fex1124,g_avg_et2_cent3_fey1124);
   gre->SetName("g_avg_et2_cent3");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent31124 = new TH1F("Graph_g_avg_et2_cent31124","Graph",100,0,185.8);
   Graph_g_avg_et2_cent31124->SetMinimum(1);
   Graph_g_avg_et2_cent31124->SetMaximum(6928544);
   Graph_g_avg_et2_cent31124->SetDirectory(nullptr);
   Graph_g_avg_et2_cent31124->SetStats(0);
   Graph_g_avg_et2_cent31124->SetLineWidth(2);
   Graph_g_avg_et2_cent31124->SetMarkerStyle(20);
   Graph_g_avg_et2_cent31124->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent31124->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent31124->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent31124->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent31124->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent31124->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent31124->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent31124->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent31124->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent31124->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent31124->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent31124->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent31124->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent31124->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent31124->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent31124->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent31124->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent31124->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent31124->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent31124->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent31124);
   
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
      tex = new TLatex(0.19,0.75,"6-8%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
